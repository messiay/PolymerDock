import os
import sys
import numpy as np
from rdkit import Chem
import mdtraj as md
import yaml
import logging

logger = logging.getLogger('simdock')

# OpenMM imports — all optional; pipeline falls back gracefully if unavailable
OPENMM_ERROR = None
try:
    from openmm.app import PDBFile, Modeller, ForceField, DCDReporter, PDBReporter, HBonds  # type: ignore[import-untyped]
    from openmm import LangevinIntegrator, MonteCarloBarostat, Platform, unit  # type: ignore[import-untyped]
    import openmm as mm  # type: ignore[import-untyped]
    from openff.toolkit.topology import Molecule  # type: ignore[import-not-found]
    from openmmforcefields.generators import GAFFTemplateGenerator  # type: ignore[import-not-found]
    OPENMM_AVAILABLE = True
except ImportError as e:
    import sys
    OPENMM_ERROR = str(e)
    logger.warning(f"OpenMM or openmmforcefields import failed: {e}")
    OPENMM_AVAILABLE = False

def run_md_simulation(complex_pdb, ligand_pdb, config, quick_test=True, enzyme_data=None, seed=None):
    """
    Runs a literature-standard OpenMM molecular dynamics simulation:
      1. Solvation: TIP3P water box + 0.15 M NaCl (neutralized), configurable padding
      2. Partial charges: OpenFF NAGL AM1-BCC (with fallback to Gasteiger)
      3. Energy Minimization: unrestrained (max 500 steps)
      4. Heating & NVT Equilibration: heavy-atom restrained (k=1000 kJ/mol/nm^2)
      5. Two-stage NPT Equilibration: gentle restraint (k=100) -> unrestrained (k=0)
      6. Production Run: unrestrained Langevin dynamics at enzyme-specific temperature
    Falls back to mock trajectory if OpenMM or dependencies are unavailable.
    """
    out_dir = config['paths'].get('output_dir', './results')
    os.makedirs(out_dir, exist_ok=True)
    trajectory_dcd = os.path.join(out_dir, "trajectory.dcd")
    solvated_pdb = trajectory_dcd.replace('.dcd', '_solvated_top.pdb')
    
    for fpath in [trajectory_dcd, solvated_pdb]:
        if os.path.exists(fpath):
            try:
                os.remove(fpath)
            except Exception as e:
                logger.warning(f"Could not remove existing file {fpath}: {e}")
    
    if not OPENMM_AVAILABLE:
        logger.warning("OpenMM or openmmforcefields not available. Falling back to mock trajectory.")
        return generate_mock_trajectory(complex_pdb, trajectory_dcd), True, None
        
    try:
        md_cfg = config.get('md', {})
        temp_K = float(
            (enzyme_data or {}).get('temperature_K', md_cfg.get('temperature_K', 300.0))
        )
        salt_molar = float(md_cfg.get('salt_molar', 0.15))
        restraint_k = float(md_cfg.get('restraint_k_kj_mol_nm2', 1000.0))
        charge_method = str(md_cfg.get('charge_method', 'nagl_am1bcc')).lower()
        report_interval_ps = float(md_cfg.get('report_interval_ps', 10.0))

        # 1. Load ligand and register GAFF2 parameters with AM1-BCC-grade partial charges
        ligand_mol = Chem.MolFromPDBFile(ligand_pdb, removeHs=False)
        if ligand_mol is None:
            ligand_mol = Chem.MolFromPDBFile(ligand_pdb, removeHs=True)
            
        ff = ForceField('amber14-all.xml', 'amber14/tip3pfb.xml')
        
        try:
            from openff.toolkit.topology import Molecule
            off_mol = Molecule.from_rdkit(ligand_mol, allow_undefined_stereo=True)
            assigned_charge_method = None
            if charge_method == 'nagl_am1bcc':
                try:
                    from openff.toolkit.utils.nagl_wrapper import NAGLToolkitWrapper
                    nagl = NAGLToolkitWrapper()
                    for model_name in ('openff-gnn-am1bcc-1.0.0.pt', 'openff-gnn-am1bcc-0.1.0-rc.3.pt'):
                        try:
                            off_mol.assign_partial_charges(partial_charge_method=model_name, toolkit_registry=nagl)
                            assigned_charge_method = model_name
                            break
                        except Exception as me:
                            logger.debug(f"NAGL model {model_name} failed: {me}")
                except Exception as ne:
                    logger.warning(f"NAGLToolkitWrapper unavailable ({ne}); falling back to Gasteiger.")
            if assigned_charge_method is None:
                off_mol.assign_partial_charges(partial_charge_method='gasteiger')
                assigned_charge_method = 'gasteiger'
            logger.info(f"Ligand partial charges assigned using: {assigned_charge_method}")
            gaff = GAFFTemplateGenerator(off_mol, forcefield='gaff-2.11')
        except ImportError:
            raise RuntimeError("openff-toolkit is not installed; small-molecule parameterization is unavailable.")
        except Exception as e:
            raise RuntimeError(f"Failed to parameterize ligand with GAFF: {e}")
            
        ff.registerTemplateGenerator(gaff.generator)
        
        # 2. Load complex and solvate with configurable padding & physiological ionic strength
        padding_angstrom = float(md_cfg.get('solvation_padding_A', 10.0))
        padding_nm = padding_angstrom / 10.0  # Convert A to nm
        
        pdb = PDBFile(complex_pdb)
        modeller = Modeller(pdb.topology, pdb.positions)
        if not quick_test and salt_molar > 0.0:
            modeller.addSolvent(
                ff,
                model='tip3p',
                padding=padding_nm * unit.nanometers,
                ionicStrength=salt_molar * unit.molar,
                neutralize=True,
            )
            logger.info(
                f"Solvated with TIP3P + {salt_molar:.2f} M NaCl (neutralized, padding={padding_angstrom:.1f} A)."
            )
        else:
            modeller.addSolvent(ff, model='tip3p', padding=padding_nm * unit.nanometers)
        total_solvated_atoms = modeller.topology.getNumAtoms()
        logger.info(f"Solvated system prepared: {total_solvated_atoms} total atoms, T={temp_K:.1f} K.")
        
        import time
        md_start_time = time.time()
        
        # 3. Create OpenMM System
        system = ff.createSystem(modeller.topology, 
                                 nonbondedMethod=mm.app.PME,
                                 nonbondedCutoff=0.9 * unit.nanometer, 
                                 constraints=HBonds)

        # Heavy-atom positional restraint force (starts at k=0 for unrestrained minimization)
        restraint_force = None
        restrained_atom_indices = []
        if not quick_test and restraint_k > 0.0:
            solvent_res = {'HOH', 'WAT', 'SOL', 'NA', 'CL', 'K', 'Na', 'Cl', 'Na+', 'Cl-'}
            restraint_force = mm.CustomExternalForce(
                "0.5*k*periodicdistance(x, y, z, x0, y0, z0)^2"
            )
            restraint_force.addGlobalParameter("k", 0.0)
            restraint_force.addPerParticleParameter("x0")
            restraint_force.addPerParticleParameter("y0")
            restraint_force.addPerParticleParameter("z0")
            pos_nm = modeller.positions.value_in_unit(unit.nanometers)
            for atom in modeller.topology.atoms():
                if atom.element is None or atom.element.symbol == 'H':
                    continue
                if atom.residue.name in solvent_res:
                    continue
                p = pos_nm[atom.index]
                restraint_force.addParticle(atom.index, [p[0], p[1], p[2]])
                restrained_atom_indices.append(atom.index)
            system.addForce(restraint_force)
            logger.info(f"Configured heavy-atom positional restraints on {len(restrained_atom_indices)} atoms.")
                                 
        # 4. Select compute platform and initialize simulation with robust fallback
        integrator_min = LangevinIntegrator(temp_K * unit.kelvin, 
                                            1.0 / unit.picoseconds, 
                                            2.0 * unit.femtoseconds)
        if seed is not None:
            integrator_min.setRandomNumberSeed(int(seed))
        
        simulation = None
        selected_platform_name = None
        for p_name in ['CUDA', 'OpenCL', 'CPU', 'Reference']:
            try:
                platform = Platform.getPlatformByName(p_name)
                sim_test = mm.app.Simulation(modeller.topology, system, integrator_min, platform)
                sim_test.context.setPositions(modeller.positions)
                simulation = sim_test
                selected_platform_name = p_name
                break
            except Exception as platform_err:
                logger.info(f"Platform {p_name} initialization failed: {platform_err}. Trying next platform...")
                continue
                
        if simulation is None:
            raise RuntimeError("No working OpenMM compute platform (CUDA/OpenCL/CPU/Reference) could be initialized.")
            
        logger.info(f"Running simulation on platform: {selected_platform_name} (T={temp_K:.1f} K)")
        
        min_steps = int(md_cfg.get('minimization_steps', 500))
        logger.info(f"Minimizing system energy unrestrained (max {min_steps} steps)...")
        simulation.minimizeEnergy(maxIterations=min_steps)
        
        # Save minimized positions & update restraint reference positions to minimized geometry
        minimized_positions = simulation.context.getState(getPositions=True).getPositions()
        if restraint_force is not None:
            min_pos_nm = minimized_positions.value_in_unit(unit.nanometers)
            for p_idx, atom_idx in enumerate(restrained_atom_indices):
                p = min_pos_nm[atom_idx]
                restraint_force.setParticleParameters(p_idx, atom_idx, [p[0], p[1], p[2]])
            restraint_force.updateParametersInContext(simulation.context)
        
        # Save the solvated topology PDB so analyze_trajectory can use it as topology reference
        solvated_pdb = trajectory_dcd.replace('.dcd', '_solvated_top.pdb')
        with open(solvated_pdb, 'w') as fout:
            PDBFile.writeFile(modeller.topology, minimized_positions, fout)
        
        if quick_test:
            # =========================================================
            # Quick test mode: abbreviated protocol
            # =========================================================
            logger.info("Running abbreviated NVT equilibration (50 steps)...")
            simulation.context.setVelocitiesToTemperature(temp_K * unit.kelvin)
            simulation.step(50)
            
            logger.info("Running abbreviated NPT equilibration (50 steps)...")
            barostat = MonteCarloBarostat(1.0 * unit.atmosphere, temp_K * unit.kelvin)
            system.addForce(barostat)
            simulation.context.reinitialize(preserveState=True)
            simulation.step(50)
            
            logger.info("Running abbreviated production MD (500 steps)...")
            report_interval = 100
            simulation.reporters.append(DCDReporter(trajectory_dcd, report_interval))
            simulation.step(500)
            
        else:
            # =========================================================
            # Literature-standard protocol:
            #   Heating (restrained) -> NVT (restrained) ->
            #   2-stage NPT (soft restraint -> unrestrained) -> Production
            # =========================================================
            if restraint_force is not None:
                simulation.context.setParameter("k", restraint_k)

            # Gradual Heating Ramp (10 K -> temp_K in 10 K increments, 1 ps per step)
            target_t_int = int(round(temp_K))
            temps = list(range(10, target_t_int, 10)) + [temp_K]
            heating_steps_per_inc = 500  # 1.0 ps per increment (dt = 2 fs)
            logger.info(f"Heating system from 10 K to {temp_K:.1f} K ({len(temps)} steps, k={restraint_k:.0f} kJ/mol/nm^2)...")
            simulation.context.setVelocitiesToTemperature(10.0 * unit.kelvin)
            for t_val in temps:
                simulation.integrator.setTemperature(t_val * unit.kelvin)
                simulation.step(heating_steps_per_inc)
            simulation.integrator.setTemperature(temp_K * unit.kelvin)
            logger.info("Heating complete. Starting restrained NVT equilibration.")
            
            # NVT Equilibration (heavy-atom restrained)
            nvt_ps = float(md_cfg.get('equilibration_nvt_ps', 100))
            nvt_steps = int(round(nvt_ps / 0.002))  # dt = 2 fs
            logger.info(f"Running restrained NVT equilibration ({nvt_ps:.1f} ps, {nvt_steps} steps, k={restraint_k:.0f})...")
            simulation.step(nvt_steps)
            
            # 2-stage NPT Equilibration
            npt_ps = float(md_cfg.get('equilibration_npt_ps', 100))
            npt_steps_total = int(round(npt_ps / 0.002))
            npt_stage1 = npt_steps_total // 2
            npt_stage2 = npt_steps_total - npt_stage1
            barostat = MonteCarloBarostat(1.0 * unit.atmosphere, temp_K * unit.kelvin)
            system.addForce(barostat)
            simulation.context.reinitialize(preserveState=True)
            if restraint_force is not None:
                simulation.context.setParameter("k", 100.0)
                logger.info(f"Running NPT stage 1 (gentle restraint k=100, {npt_ps/2:.1f} ps, {npt_stage1} steps)...")
                simulation.step(npt_stage1)
                simulation.context.setParameter("k", 0.0)
                logger.info(f"Running NPT stage 2 (unrestrained k=0, {npt_ps/2:.1f} ps, {npt_stage2} steps)...")
                simulation.step(npt_stage2)
            else:
                logger.info(f"Running NPT equilibration ({npt_ps:.1f} ps, {npt_steps_total} steps)...")
                simulation.step(npt_steps_total)
            
            # Unrestrained Production Run
            production_ns = float(md_cfg.get('production_ns', 0.1))
            production_steps = int(round((production_ns * 1000.0) / 0.002))
            report_interval = max(1, int(round(report_interval_ps / 0.002)))
            logger.info(
                f"Running unrestrained production MD ({production_ns:.3f} ns, {production_steps} steps, "
                f"report every {report_interval_ps:.1f} ps)..."
            )
            simulation.reporters.append(DCDReporter(trajectory_dcd, report_interval))
            simulation.step(production_steps)
        
        elapsed_s = time.time() - md_start_time
        logger.info(
            f"MD simulation completed successfully on {selected_platform_name} "
            f"({total_solvated_atoms} atoms, T={temp_K:.1f} K) in {elapsed_s:.2f}s!"
        )
        return trajectory_dcd, False, solvated_pdb
        
    except Exception as e:
        logger.warning(f"OpenMM simulation failed with error: {e}. Falling back to mock trajectory.")
        return generate_mock_trajectory(complex_pdb, trajectory_dcd), True, None

def generate_mock_trajectory(complex_pdb, output_dcd):
    """
    Generates a mock DCD trajectory containing slightly perturbed coordinates
    of the starting complex to allow offline testing and validation of analysis code.
    """
    logger.info("Generating mock DCD trajectory...")
    traj = md.load(complex_pdb)
    
    frames = []
    r = np.random.RandomState(42)
    
    # Select ligand indices using correct MDTraj comparison operators
    ligand_idx = traj.topology.select("resname UNL or resname LIG or resname POL")
    
    for f in range(10):
        frame = md.Trajectory(np.copy(traj.xyz), traj.topology)
        if len(ligand_idx) > 0:
            noise = r.normal(0.0, 0.02, size=(1, len(ligand_idx), 3))
            frame.xyz[0, ligand_idx, :] += noise[0]
        frames.append(frame)
        
    mock_traj = md.join(frames)
    mock_traj.save_dcd(output_dcd)
    logger.info(f"Mock trajectory saved to {output_dcd}")
    return output_dcd

def analyze_trajectory(trajectory_dcd, complex_pdb, config, ligand_resname='UNL', enzyme_data=None, solvated_pdb=None):
    """
    Calculates ligand RMSD and catalytic triad attack distance over the MD trajectory.
    Uses solvated_pdb as topology reference when the DCD was generated from a solvated system.
    """
    # The DCD from real OpenMM contains the solvated system (protein+ligand+water).
    # We must load it with the solvated topology, then strip water for analysis.
    topology_pdb = solvated_pdb if (solvated_pdb and os.path.exists(solvated_pdb)) else complex_pdb
    traj = md.load(trajectory_dcd, top=topology_pdb)
    
    # If loaded from solvated topology, image molecules across PBC (anchoring protein)
    # before stripping water and counterions to prevent box-wrapping distance spikes.
    if solvated_pdb and os.path.exists(solvated_pdb):
        if traj.unitcell_lengths is not None:
            try:
                protein_mols = [
                    m for m in traj.topology.find_molecules()
                    if any(a.residue.is_protein for a in m)
                ]
                if protein_mols:
                    traj.image_molecules(inplace=True, anchor_molecules=protein_mols)
                else:
                    traj.image_molecules(inplace=True)
            except Exception as img_err:
                logger.warning(f"PBC image_molecules failed ({img_err}); continuing without re-imaging.")
        dry_idx = traj.topology.select("not water and not (resname NA or resname CL or resname K or resname Na or resname Cl)")
        traj = traj.atom_slice(dry_idx)
    
    # 1. Superpose protein to align frames (align vs frame 0) and compute protein CA RMSD
    protein_idx = traj.topology.select("protein")
    if len(protein_idx) > 0:
        traj.superpose(traj, frame=0, atom_indices=protein_idx)
    ca_idx = traj.topology.select("protein and name CA")
    if len(ca_idx) > 0:
        protein_rmsd = md.rmsd(traj, traj, frame=0, atom_indices=ca_idx) * 10.0
    else:
        protein_rmsd = np.zeros(traj.n_frames)
        
    # 2. Compute ligand RMSD vs frame 0 (in Angstroms)
    ligand_idx = traj.topology.select(f"resname {ligand_resname} or resname LIG or resname POL")
    if len(ligand_idx) == 0:
        ligand_idx = traj.topology.select("not protein and not water")
        
    if len(ligand_idx) > 0:
        rmsd = md.rmsd(traj, traj, frame=0, atom_indices=ligand_idx) * 10.0 # nm to A
    else:
        rmsd = np.zeros(traj.n_frames)
        
    # Determine residue numbering offset from original complex
    try:
        dry_ref = md.load(complex_pdb)
        protein_residues = [r for r in dry_ref.topology.residues if r.is_protein]
        first_resSeq = protein_residues[0].resSeq
        offset = first_resSeq - 1
    except Exception:
        offset = 0

    # 3. Compute catalytic distance & Burgi-Dunitz angle over trajectory
    nuc_idx = []
    if enzyme_data:
        nuc_res_num = enzyme_data.get('nucleophile_res_num', 160)
        nuc_res_name = enzyme_data.get('nucleophile_res_name', 'SER')
        nuc_atom = enzyme_data.get('nucleophile_atom_name', 'OG')
        
        if solvated_pdb and os.path.exists(solvated_pdb):
            nuc_res_num_solvated = nuc_res_num - offset
        else:
            nuc_res_num_solvated = nuc_res_num
            
        nuc_idx = traj.topology.select(f"resSeq {nuc_res_num_solvated} and name {nuc_atom}")
        
    if len(nuc_idx) == 0:
        fallback_res = 160 - offset if (solvated_pdb and os.path.exists(solvated_pdb)) else 160
        nuc_idx = traj.topology.select(f"resname SER and residue {fallback_res} and name OG")
    if len(nuc_idx) == 0:
        nuc_idx = traj.topology.select("resname SER and name OG")
    if len(nuc_idx) == 0:
        nuc_idx = traj.topology.select("name OG")
        
    # Identify scissile carbons with bond-class specificity on the first frame
    ligand_carbons = [idx for idx in ligand_idx if traj.topology.atom(idx).element.symbol == 'C']
    ligand_oxygens = [idx for idx in ligand_idx if traj.topology.atom(idx).element.symbol == 'O']
    ligand_nitrogens = [idx for idx in ligand_idx if traj.topology.atom(idx).element.symbol == 'N']
    
    scissile_bond_type = enzyme_data.get('scissile_bond_type', 'ester_carbonyl') if enzyme_data else 'ester_carbonyl'
    
    scissile_pairs = []      # list of (c_idx, [o_idx...]) matching bond class
    fallback_pairs = []      # any carbonyl (for negative controls)
    bond_class_match = False
    xyz0 = traj.xyz[0]
    
    if scissile_bond_type == 'glycosidic_carbon':
        for c_idx in ligand_carbons:
            bonded_os = [
                o_idx for o_idx in ligand_oxygens
                if np.linalg.norm(xyz0[c_idx] - xyz0[o_idx]) * 10.0 <= 1.5
            ]
            if len(bonded_os) >= 2:
                scissile_pairs.append((c_idx, bonded_os))
        bond_class_match = len(scissile_pairs) > 0
    else:
        ester_pairs = []
        amide_pairs = []
        for c_idx in ligand_carbons:
            c_pos = xyz0[c_idx]
            carbonyl_os = [
                o_idx for o_idx in ligand_oxygens
                if 1.15 <= np.linalg.norm(c_pos - xyz0[o_idx]) * 10.0 <= 1.30
            ]
            if not carbonyl_os:
                continue
            fallback_pairs.append((c_idx, carbonyl_os))

            has_n = any(
                np.linalg.norm(c_pos - xyz0[n_idx]) * 10.0 <= 1.55
                for n_idx in ligand_nitrogens
            )
            if has_n:
                amide_pairs.append((c_idx, carbonyl_os))
                continue

            single_os = [
                o_idx for o_idx in ligand_oxygens
                if 1.30 < np.linalg.norm(c_pos - xyz0[o_idx]) * 10.0 <= 1.50
            ]
            is_true_ester = any(
                any(
                    c2 != c_idx and np.linalg.norm(xyz0[o_idx] - xyz0[c2]) * 10.0 <= 1.60
                    for c2 in ligand_carbons
                )
                for o_idx in single_os
            )
            if is_true_ester:
                ester_pairs.append((c_idx, carbonyl_os))

        if scissile_bond_type == 'amide_carbonyl':
            if amide_pairs:
                scissile_pairs = amide_pairs
                bond_class_match = True
            else:
                scissile_pairs = fallback_pairs
        else:
            if ester_pairs:
                scissile_pairs = ester_pairs
                bond_class_match = True
            else:
                scissile_pairs = fallback_pairs
                
    distances = []
    attack_angles = []
    if len(nuc_idx) > 0 and len(scissile_pairs) > 0:
        nuc_atom = nuc_idx[0]
        for frame in range(traj.n_frames):
            frame_xyz = traj.xyz[frame]
            p_nuc = frame_xyz[nuc_atom]
            best_d = float('inf')
            best_c = None
            best_os = []
            for c_idx, o_idxs in scissile_pairs:
                d_ang = float(np.linalg.norm(frame_xyz[c_idx] - p_nuc) * 10.0)
                if d_ang < best_d:
                    best_d = d_ang
                    best_c = c_idx
                    best_os = o_idxs
            distances.append(best_d)
            if best_c is not None and best_os:
                p_c = frame_xyz[best_c]
                p_o = frame_xyz[best_os[0]]
                v1 = p_nuc - p_c
                v2 = p_o - p_c
                denom = np.linalg.norm(v1) * np.linalg.norm(v2)
                if denom > 1e-8:
                    ang = float(np.degrees(np.arccos(np.clip(np.dot(v1, v2) / denom, -1.0, 1.0))))
                else:
                    ang = float('nan')
            else:
                ang = float('nan')
            attack_angles.append(ang)
        distances = np.array(distances)
        attack_angles = np.array(attack_angles)
    else:
        distances = np.ones(traj.n_frames) * 99.9
        attack_angles = np.full(traj.n_frames, np.nan)
        
    # Compute stability metrics using mechanism/enzyme-specific cutoffs
    mechanism = enzyme_data.get('mechanism', 'serine_hydrolase') if enzyme_data else 'serine_hydrolase'
    mech_params = config.get('mechanism_params', {}).get(mechanism, {})
    cutoff_static = mech_params.get(
        'cutoff_distance',
        enzyme_data.get('catalytic_cutoff_override', config['filters'].get('catalytic_cutoff', 4.5))
        if enzyme_data else config['filters'].get('catalytic_cutoff', 4.5)
    )
    cutoff_md = min(config['filters'].get('catalytic_cutoff_md', 5.0), cutoff_static + 0.5)
    min_rmsd_threshold = config['filters'].get('min_stability_rmsd', 3.0)
    required_fraction = config['filters'].get('catalytic_time_fraction', 0.5)
    
    rmsd_stable_fraction = np.mean(rmsd < min_rmsd_threshold)
    catalytic_stable_fraction = np.mean(distances < cutoff_md)
    valid_angles = attack_angles[np.isfinite(attack_angles)]
    avg_angle = float(np.mean(valid_angles)) if len(valid_angles) > 0 else None
    productive_mask = (
        (distances < cutoff_md) &
        np.isfinite(attack_angles) &
        (attack_angles >= 80.0) &
        (attack_angles <= 130.0)
    )
    productive_fraction = float(np.mean(productive_mask))
    
    verdict = 'STABLE' if (rmsd_stable_fraction >= required_fraction and catalytic_stable_fraction >= required_fraction) else 'UNSTABLE'
    
    return {
        'rmsd': rmsd.tolist(),
        'protein_rmsd': protein_rmsd.tolist(),
        'distances': distances.tolist(),
        'attack_angles': [None if not np.isfinite(a) else float(a) for a in attack_angles],
        'avg_rmsd': float(np.mean(rmsd)),
        'max_rmsd': float(np.max(rmsd)),
        'avg_protein_rmsd': float(np.mean(protein_rmsd)),
        'max_protein_rmsd': float(np.max(protein_rmsd)),
        'avg_distance': float(np.mean(distances)),
        'avg_attack_angle': avg_angle,
        'rmsd_stable_fraction': float(rmsd_stable_fraction),
        'catalytic_stable_fraction': float(catalytic_stable_fraction),
        'productive_geometry_fraction': productive_fraction,
        'bond_class_match': bool(bond_class_match),
        'verdict': verdict
    }
