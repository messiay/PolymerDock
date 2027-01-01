"""
run_benchmark.py
----------------
Literature-standard multi-system polymer-enzyme docking & OpenMM MD benchmark.

Default panel (3 positive plastic hydrolases + 1 negative control):
  1. PETase_PET           (5XJH + PET 4-mer,   303 K, pH 7.0, 0.15 M NaCl) [POSITIVE]
  2. LCC_PET              (4EB0 + PET 4-mer,   338 K, pH 7.5, 0.15 M NaCl) [POSITIVE]
  3. Cutinase_PLA         (3GBS + L-PLA 6-mer, 310 K, pH 7.5, 0.15 M NaCl) [POSITIVE]
  4. PETase_Nylon6_NegCtrl(5XJH + Nylon-6 4-mer, 303 K, pH 7.0, 0.15 M NaCl) [NEGATIVE]

Usage examples:
  # Quick verification (0.5 ns production per system, ~8-10 min/system on RTX 3050):
  python run_benchmark.py --production-ns 0.5 --replicates 1

  # Overnight standard screening (10 ns x 3 replicates):
  python run_benchmark.py --production-ns 10.0 --replicates 3 --skip-completed

  # Cloud GPU publication run (50 ns x 3 replicates):
  python run_benchmark.py --production-ns 50.0 --replicates 3 --skip-completed
"""

import argparse
import copy
import csv
import json
import logging
import os
import sys
import time
import urllib.request
import yaml
import numpy as np

sys.path.insert(0, os.path.abspath(os.path.dirname(__file__)))

from rdkit import Chem
from src.builder import build_polymer, get_active_site_center, validate_input_structure
from src.docking import dock_anchor
from src.grower import grow_polymer
from src.optimizer import local_grid_optimize
from src.propka_utils import correct_protonation_states
from src.scanner import scan_catalytic_viability
from src.scorer import score_binding
from src.utils import save_complex
from src.validator import analyze_trajectory, run_md_simulation, OPENMM_AVAILABLE, OPENMM_ERROR


BENCHMARK_SYSTEMS = [
    {
        "id": "PETase_PET",
        "label": "PETase + PET 4-mer (30°C)",
        "enzyme": "PETase",
        "polymer": "PET 4-mer",
        "smiles": "OCCOC(=O)c1ccc(C(=O)O)cc1",
        "linkage_type": "ester",
        "anchor_length": 2,
        "chain_length": 4,
        "temperature_K": 303.0,
        "ph": 7.0,
        "salt_molar": 0.15,
        "expected_activity": "POSITIVE",
        "citation": "Yoshida et al. 2016 Science; Zheng et al. 2024 ACS Catal",
    },
    {
        "id": "LCC_PET",
        "label": "LCC + PET 4-mer (65°C)",
        "enzyme": "LCC_Cutinase",
        "polymer": "PET 4-mer",
        "smiles": "OCCOC(=O)c1ccc(C(=O)O)cc1",
        "linkage_type": "ester",
        "anchor_length": 2,
        "chain_length": 4,
        "temperature_K": 338.0,
        "ph": 7.5,
        "salt_molar": 0.15,
        "expected_activity": "POSITIVE",
        "citation": "Sulaiman et al. 2012 AEM; Tournier et al. 2020 Nature",
    },
    {
        "id": "Cutinase_PLA",
        "label": "AoCut + L-PLA 6-mer (37°C)",
        "enzyme": "Cutinase",
        "polymer": "L-PLA 6-mer",
        "smiles": "O[C@H](C)C(=O)O",
        "linkage_type": "ester",
        "anchor_length": 3,
        "chain_length": 6,
        "temperature_K": 310.0,
        "ph": 7.5,
        "salt_molar": 0.15,
        "expected_activity": "POSITIVE",
        "citation": "Maeda et al. 2005 Appl Microbiol Biotechnol; Liu et al. 2009",
    },
    {
        "id": "PETase_Nylon6_NegCtrl",
        "label": "PETase + Nylon-6 4-mer (NegCtrl)",
        "enzyme": "PETase",
        "polymer": "Nylon-6 4-mer",
        "smiles": "NCCCCCC(=O)O",
        "linkage_type": "amide",
        "anchor_length": 2,
        "chain_length": 4,
        "temperature_K": 303.0,
        "ph": 7.0,
        "salt_molar": 0.15,
        "expected_activity": "NEGATIVE",
        "citation": "Negative control: amide-bond polyamide vs esterase triad",
    },
]


def setup_logger(log_path):
    os.makedirs(os.path.dirname(log_path), exist_ok=True)
    logger = logging.getLogger("simdock")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    fh = logging.FileHandler(log_path, encoding="utf-8")
    fh.setFormatter(fmt)
    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(sh)
    return logger


def run_single_system(sys_spec, replicate_idx, seed, base_config, enzymes_db, args, logger):
    sys_id = sys_spec["id"]
    run_name = f"{sys_id}_rep{replicate_idx}"
    run_dir = os.path.join(args.output_dir, run_name)
    os.makedirs(run_dir, exist_ok=True)
    summary_path = os.path.join(run_dir, "summary.json")

    if args.skip_completed and os.path.exists(summary_path):
        logger.info(f"[SKIP] {run_name} already completed ({summary_path}).")
        with open(summary_path, "r", encoding="utf-8") as f:
            return json.load(f)

    t_sys_start = time.time()
    logger.info("=" * 72)
    logger.info(
        f"SYSTEM: {run_name} | {sys_spec['label']} | Expected: {sys_spec['expected_activity']} | "
        f"T={sys_spec['temperature_K']} K, pH={sys_spec['ph']}, NaCl={sys_spec['salt_molar']} M, seed={seed}"
    )
    logger.info("=" * 72)

    if not OPENMM_AVAILABLE:
        raise RuntimeError(f"OpenMM environment incomplete: {OPENMM_ERROR}")

    cfg = copy.deepcopy(base_config)
    cfg["paths"]["output_dir"] = run_dir
    cfg["docking"]["anchor_length"] = sys_spec["anchor_length"]
    cfg["docking"]["random_seed"] = seed
    cfg["md"]["temperature_K"] = sys_spec["temperature_K"]
    cfg["md"]["salt_molar"] = sys_spec["salt_molar"]
    cfg["md"]["equilibration_nvt_ps"] = args.equil_nvt_ps
    cfg["md"]["equilibration_npt_ps"] = args.equil_npt_ps
    cfg["md"]["production_ns"] = args.production_ns
    cfg["md"]["report_interval_ps"] = args.report_interval_ps

    enzyme_data = copy.deepcopy(enzymes_db[sys_spec["enzyme"]])
    enzyme_data["temperature_K"] = sys_spec["temperature_K"]
    enzyme_data["ph"] = sys_spec["ph"]

    # 1. Structure preparation (PropKa + PDBFixer at literature pH)
    raw_pdb = os.path.join("data", f"{enzyme_data['pdb_id'].lower()}.pdb")
    if not os.path.exists(raw_pdb):
        os.makedirs("data", exist_ok=True)
        logger.info(f"Downloading {enzyme_data['pdb_id']} from RCSB...")
        urllib.request.urlretrieve(f"https://files.rcsb.org/download/{enzyme_data['pdb_id']}.pdb", raw_pdb)

    pdb_file = correct_protonation_states(raw_pdb, ph=sys_spec["ph"], output_dir=run_dir)
    center = get_active_site_center(pdb_file, enzyme_data["catalytic_residues"])
    logger.info(f"Active site center: [{center[0]:.2f}, {center[1]:.2f}, {center[2]:.2f}]")

    # 2. Exact condensation polymer & anchor building
    full_poly = build_polymer(sys_spec["smiles"], sys_spec["chain_length"], cfg, linkage_type=sys_spec["linkage_type"])
    ok, checks = validate_input_structure(full_poly)
    if not ok:
        raise RuntimeError(f"Full polymer validation failed for {run_name}: {checks}")
    full_heavy = Chem.RemoveHs(full_poly).GetNumAtoms()
    logger.info(f"Built {sys_spec['polymer']}: {full_heavy} heavy atoms, {full_poly.GetNumAtoms()} total atoms.")

    anchor_base = build_polymer(sys_spec["smiles"], sys_spec["anchor_length"], cfg, linkage_type=sys_spec["linkage_type"])
    anchor_heavy = Chem.RemoveHs(anchor_base).GetNumAtoms()
    logger.info(f"Built {sys_spec['anchor_length']}-mer anchor: {anchor_heavy} heavy atoms, {anchor_base.GetNumAtoms()} total atoms.")

    # 3. AutoDock Vina anchor docking
    anchor_poses = dock_anchor(anchor_base, pdb_file, center, cfg)
    if not anchor_poses:
        raise RuntimeError(f"Docking yielded 0 anchor poses for {run_name}.")
    logger.info(f"Docked {len(anchor_poses)} anchor poses.")

    # 4. Condensation growth & local grid optimization
    grown_poses = []
    for i, ap in enumerate(anchor_poses):
        grown = grow_polymer(ap, sys_spec["smiles"], sys_spec["chain_length"], pdb_file, cfg, linkage_type=sys_spec["linkage_type"])
        if grown is not None:
            opt = local_grid_optimize(grown, pdb_file, enzyme_data, cfg)
            grown_poses.append((i + 1, opt))
            logger.info(f"  Pose {i+1}/{len(anchor_poses)}: growth OK ({opt.GetNumAtoms()} atoms)")
        else:
            logger.info(f"  Pose {i+1}/{len(anchor_poses)}: growth FAIL (clash)")

    if not grown_poses:
        raise RuntimeError(f"All {len(anchor_poses)} poses failed during growth for {run_name}.")
    logger.info(f"Growth survival: {len(grown_poses)}/{len(anchor_poses)} poses.")

    # 5. Catalytic geometry filter & static empirical MM/SASA scoring
    evaluated = []
    for pose_num, g_mol in grown_poses:
        lig_pdb = os.path.join(run_dir, f"grown_pose_{pose_num}.pdb")
        cplx_pdb = os.path.join(run_dir, f"complex_pose_{pose_num}.pdb")
        Chem.MolToPDBFile(g_mol, lig_pdb)
        save_complex(pdb_file, g_mol, cplx_pdb)

        geom = scan_catalytic_viability(cplx_pdb, enzyme_data, cfg, return_details=True)
        sc = score_binding(cplx_pdb, ligand_resname="UNL", config=cfg)
        evaluated.append({
            "pose_num": pose_num,
            "ligand_pdb": lig_pdb,
            "complex_pdb": cplx_pdb,
            "geom": geom,
            "score": sc,
        })

    # Prefer catalytically proximate poses (regardless of bond class so negctrl gets closest pose)
    prox = [e for e in evaluated if e["geom"]["verdict"] == "PASS"]
    if prox:
        prox.sort(key=lambda e: e["score"]["final_score"])
        best = prox[0]
        selection_mode = "catalytic_pass"
    else:
        evaluated.sort(key=lambda e: e["score"]["final_score"] + 100.0 * e["geom"]["distance"])
        best = evaluated[0]
        selection_mode = "induced_fit_fallback"

    logger.info(
        f"Selected Pose {best['pose_num']} ({selection_mode}): "
        f"dist={best['geom']['distance']:.2f} A, angle={best['geom']['attack_angle']}, "
        f"bond_class_match={best['geom']['bond_class_match']}, "
        f"catalytic_verdict={best['geom']['catalytic_verdict']}, "
        f"static_score={best['score']['final_score']:.2f} kcal/mol"
    )

    # 6. Full literature-standard OpenMM CUDA MD
    t_md_start = time.time()
    traj_dcd, is_mock, solvated_pdb = run_md_simulation(
        best["complex_pdb"],
        best["ligand_pdb"],
        cfg,
        quick_test=False,
        enzyme_data=enzyme_data,
        seed=seed,
    )
    md_wall_s = time.time() - t_md_start
    if is_mock:
        raise RuntimeError(f"OpenMM fell back to MOCK trajectory for {run_name}!")

    # 7. Trajectory analysis & trajectory-averaged MM/SASA
    analysis = analyze_trajectory(
        traj_dcd,
        best["complex_pdb"],
        cfg,
        ligand_resname="UNL",
        enzyme_data=enzyme_data,
        solvated_pdb=solvated_pdb,
    )
    traj_score = score_binding(
        best["complex_pdb"],
        trajectory_dcd=traj_dcd,
        ligand_resname="UNL",
        config=cfg,
        solvated_pdb=solvated_pdb,
    )

    # Save per-frame timeseries CSV
    ts_path = os.path.join(run_dir, "timeseries.csv")
    n_frames = len(analysis["rmsd"])
    with open(ts_path, "w", newline="", encoding="utf-8") as cf:
        writer = csv.writer(cf)
        writer.writerow(["frame", "time_ps", "ligand_rmsd_A", "protein_ca_rmsd_A", "catalytic_dist_A", "attack_angle_deg"])
        for i in range(n_frames):
            t_ps = (i + 1) * args.report_interval_ps
            ang = analysis["attack_angles"][i]
            writer.writerow([
                i + 1,
                f"{t_ps:.2f}",
                f"{analysis['rmsd'][i]:.4f}",
                f"{analysis['protein_rmsd'][i]:.4f}",
                f"{analysis['distances'][i]:.4f}",
                "" if ang is None else f"{ang:.2f}",
            ])

    # Classify overall benchmark verdict combining geometry + bond chemistry
    if not analysis["bond_class_match"]:
        overall_verdict = "NON_SUBSTRATE"
    else:
        overall_verdict = analysis["verdict"]

    total_wall_s = time.time() - t_sys_start
    prod_ns_per_day = (args.production_ns / max(md_wall_s, 1e-6)) * 86400.0

    summary = {
        "run_name": run_name,
        "system_id": sys_id,
        "label": sys_spec["label"],
        "replicate": replicate_idx,
        "seed": seed,
        "enzyme": sys_spec["enzyme"],
        "pdb_id": enzyme_data["pdb_id"],
        "polymer": sys_spec["polymer"],
        "expected_activity": sys_spec["expected_activity"],
        "temperature_K": sys_spec["temperature_K"],
        "ph": sys_spec["ph"],
        "salt_molar": sys_spec["salt_molar"],
        "production_ns": args.production_ns,
        "equil_nvt_ps": args.equil_nvt_ps,
        "equil_npt_ps": args.equil_npt_ps,
        "report_interval_ps": args.report_interval_ps,
        "n_frames": n_frames,
        "grown_survived": len(grown_poses),
        "docked_modes": len(anchor_poses),
        "selected_pose": best["pose_num"],
        "selection_mode": selection_mode,
        "static_dist_A": round(best["geom"]["distance"], 3),
        "static_angle_deg": None if best["geom"]["attack_angle"] is None else round(best["geom"]["attack_angle"], 2),
        "static_score_kcal_mol": round(best["score"]["final_score"], 2),
        "static_buried_sasa_A2": round(best["score"]["buried_sasa"], 2),
        "bond_class_match": bool(analysis["bond_class_match"]),
        "is_mock": bool(is_mock),
        "avg_ligand_rmsd_A": round(analysis["avg_rmsd"], 3),
        "max_ligand_rmsd_A": round(analysis["max_rmsd"], 3),
        "avg_protein_ca_rmsd_A": round(analysis["avg_protein_rmsd"], 3),
        "max_protein_ca_rmsd_A": round(analysis["max_protein_rmsd"], 3),
        "avg_catalytic_dist_A": round(analysis["avg_distance"], 3),
        "avg_attack_angle_deg": None if analysis["avg_attack_angle"] is None else round(analysis["avg_attack_angle"], 2),
        "rmsd_stable_fraction": round(analysis["rmsd_stable_fraction"], 3),
        "catalytic_stable_fraction": round(analysis["catalytic_stable_fraction"], 3),
        "productive_geometry_fraction": round(analysis["productive_geometry_fraction"], 3),
        "traj_mm_sasa_kcal_mol": round(traj_score["final_score"], 2),
        "traj_buried_sasa_A2": round(traj_score["buried_sasa"], 2),
        "geometric_md_verdict": analysis["verdict"],
        "overall_verdict": overall_verdict,
        "md_wall_s": round(md_wall_s, 2),
        "total_wall_s": round(total_wall_s, 2),
        "effective_ns_per_day": round(prod_ns_per_day, 2),
        "timeseries_csv": ts_path,
        "trajectory_dcd": traj_dcd,
        "solvated_pdb": solvated_pdb,
        "citation": sys_spec["citation"],
    }

    with open(summary_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    logger.info(
        f"[DONE] {run_name}: overall={overall_verdict} (geom={analysis['verdict']}, bond_match={analysis['bond_class_match']}) | "
        f"ligRMSD={summary['avg_ligand_rmsd_A']:.2f} A | protCA={summary['avg_protein_ca_rmsd_A']:.2f} A | "
        f"catDist={summary['avg_catalytic_dist_A']:.2f} A | angle={summary['avg_attack_angle_deg']} deg | "
        f"MM/SASA={summary['traj_mm_sasa_kcal_mol']:.2f} kcal/mol | wall={md_wall_s:.1f}s"
    )
    return summary


def write_summary_csv(summaries, out_csv):
    if not summaries:
        return
    keys = [
        "run_name", "label", "pdb_id", "polymer", "expected_activity",
        "temperature_K", "ph", "salt_molar", "production_ns", "n_frames",
        "grown_survived", "docked_modes", "selected_pose", "bond_class_match",
        "static_dist_A", "static_score_kcal_mol",
        "avg_ligand_rmsd_A", "max_ligand_rmsd_A", "avg_protein_ca_rmsd_A",
        "avg_catalytic_dist_A", "avg_attack_angle_deg",
        "catalytic_stable_fraction", "productive_geometry_fraction",
        "traj_mm_sasa_kcal_mol", "traj_buried_sasa_A2",
        "geometric_md_verdict", "overall_verdict", "md_wall_s", "effective_ns_per_day",
    ]
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        writer.writeheader()
        for s in summaries:
            writer.writerow(s)


def generate_plots(summaries, out_png):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if not summaries:
        return

    fig, axes = plt.subplots(2, 2, figsize=(13, 9.5), dpi=300)
    palette = {
        "PETase_PET": "#1f77b4",
        "LCC_PET": "#d62728",
        "Cutinase_PLA": "#2ca02c",
        "PETase_Nylon6_NegCtrl": "#7f7f7f",
    }

    ax_lrmsd, ax_prmsd = axes[0, 0], axes[0, 1]
    ax_dist, ax_bar = axes[1, 0], axes[1, 1]

    for s in summaries:
        ts_csv = s.get("timeseries_csv")
        if not ts_csv or not os.path.exists(ts_csv):
            continue
        times, lrmsd, prmsd, dist, ang = [], [], [], [], []
        with open(ts_csv, "r", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            for row in reader:
                times.append(float(row["time_ps"]) / 1000.0)
                lrmsd.append(float(row["ligand_rmsd_A"]))
                prmsd.append(float(row["protein_ca_rmsd_A"]))
                dist.append(float(row["catalytic_dist_A"]))
                ang.append(float(row["attack_angle_deg"]) if row["attack_angle_deg"] else np.nan)

        col = palette.get(s["system_id"], "#333333")
        ls = "--" if s["expected_activity"] == "NEGATIVE" else "-"
        lbl = f"{s['label']} (rep{s['replicate']})"
        ax_lrmsd.plot(times, lrmsd, color=col, linestyle=ls, linewidth=1.6, label=lbl)
        ax_prmsd.plot(times, prmsd, color=col, linestyle=ls, linewidth=1.6, label=lbl)
        ax_dist.plot(times, dist, color=col, linestyle=ls, linewidth=1.6, label=lbl)

    ax_lrmsd.axhline(3.0, color="black", linestyle=":", linewidth=1.0, alpha=0.6, label="3.0 Å cutoff")
    ax_lrmsd.set_title("Ligand Heavy-Atom RMSD vs Time", fontweight="bold")
    ax_lrmsd.set_xlabel("Production Time (ns)")
    ax_lrmsd.set_ylabel("RMSD (Å)")
    ax_lrmsd.grid(alpha=0.25)
    ax_lrmsd.legend(fontsize=7.5, loc="best")

    ax_prmsd.set_title("Protein Cα RMSD vs Time", fontweight="bold")
    ax_prmsd.set_xlabel("Production Time (ns)")
    ax_prmsd.set_ylabel("Cα RMSD (Å)")
    ax_prmsd.grid(alpha=0.25)
    ax_prmsd.legend(fontsize=7.5, loc="best")

    ax_dist.axhline(4.5, color="black", linestyle=":", linewidth=1.0, alpha=0.6, label="4.5 Å esterase cutoff")
    ax_dist.set_title("Catalytic Distance (Ser OG – Carbonyl C)", fontweight="bold")
    ax_dist.set_xlabel("Production Time (ns)")
    ax_dist.set_ylabel("Distance (Å)")
    ax_dist.grid(alpha=0.25)
    ax_dist.legend(fontsize=7.5, loc="best")

    # Bottom-right: Trajectory MM/SASA bar chart annotated with mean angle & verdict
    labels = [f"{s['system_id']}\n(r{s['replicate']})" for s in summaries]
    scores = [s["traj_mm_sasa_kcal_mol"] for s in summaries]
    colors = [palette.get(s["system_id"], "#555555") for s in summaries]
    bars = ax_bar.bar(range(len(labels)), scores, color=colors, edgecolor="black", linewidth=0.6, alpha=0.88)
    ax_bar.axhline(0.0, color="black", linewidth=0.8)
    min_s = min(0.0, min(scores))
    max_s = max(0.0, max(scores))
    span = max(max_s - min_s, 10.0)
    ax_bar.set_ylim(min_s - 0.30 * span, max_s + 0.15 * span)
    ax_bar.set_xticks(range(len(labels)))
    ax_bar.set_xticklabels(labels, fontsize=8)
    ax_bar.set_ylabel("Trajectory MM/SASA (kcal/mol)")
    ax_bar.set_title("Trajectory-Averaged Empirical MM/SASA & Verdict", fontweight="bold")
    ax_bar.grid(axis="y", alpha=0.25)

    for b, s in zip(bars, summaries):
        h = b.get_height()
        ang_txt = f"{s['avg_attack_angle_deg']:.0f}°" if s["avg_attack_angle_deg"] is not None else "n/a"
        y_off = -0.04 * span if h < 0 else 0.04 * span
        va = "top" if h < 0 else "bottom"
        ax_bar.text(
            b.get_x() + b.get_width() / 2.0,
            h + y_off,
            f"{h:.1f}\n{ang_txt}\n{s['overall_verdict']}",
            ha="center",
            va=va,
            fontsize=6.8,
            fontweight="bold",
        )

    fig.suptitle(
        "SimDock Polymer — Literature-Parameter MD Benchmark (GAFF2/NAGL AM1-BCC, AMBER14SB, TIP3P + 0.15 M NaCl)",
        fontsize=12.5,
        fontweight="bold",
    )
    plt.tight_layout(rect=[0, 0.01, 1, 0.96])
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="SimDock Polymer literature-standard benchmark runner")
    parser.add_argument("--production-ns", type=float, default=10.0, help="Production MD length per system in ns (default: 10.0)")
    parser.add_argument("--equil-nvt-ps", type=float, default=100.0, help="Restrained NVT equilibration duration in ps")
    parser.add_argument("--equil-npt-ps", type=float, default=100.0, help="Two-stage NPT equilibration duration in ps")
    parser.add_argument("--report-interval-ps", type=float, default=10.0, help="DCD frame reporting interval in ps")
    parser.add_argument("--replicates", type=int, default=1, help="Number of independent MD replicates per system")
    parser.add_argument("--systems", type=str, default="all", help="Comma-separated system IDs or 'all'")
    parser.add_argument("--output-dir", type=str, default="results/literature_benchmark", help="Output directory")
    parser.add_argument("--skip-completed", action="store_true", help="Skip systems with existing summary.json")
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    logger = setup_logger(os.path.join(args.output_dir, "benchmark.log"))

    with open("config.yaml", "r", encoding="utf-8") as f:
        base_config = yaml.safe_load(f)
    with open("data/enzymes.json", "r", encoding="utf-8") as f:
        enzymes_db = json.load(f)

    if args.systems.lower() == "all":
        selected = BENCHMARK_SYSTEMS
    else:
        wanted = {s.strip() for s in args.systems.split(",")}
        selected = [s for s in BENCHMARK_SYSTEMS if s["id"] in wanted]
        if not selected:
            raise ValueError(f"No matching systems for '{args.systems}'. Available: {[s['id'] for s in BENCHMARK_SYSTEMS]}")

    summaries = []
    for sys_spec in selected:
        for rep in range(1, args.replicates + 1):
            seed = 42 + (rep - 1)
            res = run_single_system(sys_spec, rep, seed, base_config, enzymes_db, args, logger)
            summaries.append(res)

    out_csv = os.path.join(args.output_dir, "benchmark_summary.csv")
    out_png = os.path.join(args.output_dir, "benchmark_plots.png")
    write_summary_csv(summaries, out_csv)
    generate_plots(summaries, out_png)
    logger.info(f"Benchmark complete! Summary CSV: {out_csv} | Plots: {out_png}")


if __name__ == "__main__":
    main()
