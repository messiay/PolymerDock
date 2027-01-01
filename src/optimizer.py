"""
src/optimizer.py
----------------
Implements a rigid-body local grid search optimizer for polymer ligand poses.
Translates the ligand on a 3D grid around its current position to find the
offset that minimizes steric clashes (LJ + screened Coulomb interaction energy)
and preserves catalytic proximity.
"""

import logging
import numpy as np
from Bio.PDB import PDBParser
from rdkit import Chem
from rdkit.Chem import AllChem
from src.scorer import BACKBONE_CHARGES, get_atom_params

logger = logging.getLogger('simdock')


def _extract_protein_arrays(enzyme_pdb, enzyme_data):
    """Pre-parses protein coordinates, vdW params, charges, and nucleophile coords once."""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('enzyme', enzyme_pdb)
    model = structure[0]

    coords, R_vals, eps_vals, charges = [], [], [], []
    nuc_res_num = enzyme_data.get("nucleophile_res_num", 160)
    nuc_atom_name = enzyme_data.get("nucleophile_atom_name", "OG")
    nuc_coords = []

    for residue in model.get_residues():
        res_name = residue.get_resname()
        res_id = residue.get_id()
        if res_id[0].startswith('H_') or res_name in ['UNL', 'LIG', 'UNK', 'POL']:
            continue

        is_nuc_res = (res_id[1] == nuc_res_num)
        for atom in residue.get_atoms():
            pos = atom.get_vector().get_array()
            R_v, eps_v = get_atom_params(atom.element)
            atom_name = atom.get_name()
            q = BACKBONE_CHARGES.get(atom_name, 0.0)
            if res_name in ['ASP', 'GLU'] and atom_name in ['CG', 'CD', 'OE1', 'OE2', 'OD1', 'OD2']:
                q = -0.5
            elif res_name in ['LYS', 'ARG'] and atom_name in ['NZ', 'NH1', 'NH2', 'CZ']:
                q = 0.5
            coords.append(pos)
            R_vals.append(R_v)
            eps_vals.append(eps_v)
            charges.append(q)

            if is_nuc_res:
                if (res_name == 'ASP' and atom_name in ('OD1', 'OD2')) or \
                   (res_name == 'GLU' and atom_name in ('OE1', 'OE2')) or \
                   (atom_name == nuc_atom_name):
                    nuc_coords.append(pos)

    return (
        np.asarray(coords, dtype=np.float64),
        np.asarray(R_vals, dtype=np.float64),
        np.asarray(eps_vals, dtype=np.float64),
        np.asarray(charges, dtype=np.float64),
        np.asarray(nuc_coords, dtype=np.float64) if nuc_coords else np.empty((0, 3), dtype=np.float64),
    )


def _extract_ligand_arrays(ligand_mol, enzyme_data):
    """Extracts ligand coordinates, vdW params, Gasteiger charges, and scissile atom indices."""
    mol_copy = Chem.Mol(ligand_mol)
    try:
        AllChem.ComputeGasteigerCharges(mol_copy)
    except Exception:
        pass

    conf = mol_copy.GetConformer()
    n_atoms = mol_copy.GetNumAtoms()
    coords = np.array([conf.GetAtomPosition(i) for i in range(n_atoms)], dtype=np.float64)
    R_vals = np.empty(n_atoms, dtype=np.float64)
    eps_vals = np.empty(n_atoms, dtype=np.float64)
    charges = np.empty(n_atoms, dtype=np.float64)

    carbon_indices = []
    oxygen_indices = []
    for i, atom in enumerate(mol_copy.GetAtoms()):
        sym = atom.GetSymbol()
        R_vals[i], eps_vals[i] = get_atom_params(sym)
        q = atom.GetDoubleProp('_GasteigerCharge') if atom.HasProp('_GasteigerCharge') else 0.0
        charges[i] = float(q) if np.isfinite(q) else 0.0
        if sym == 'C':
            carbon_indices.append(i)
        elif sym == 'O':
            oxygen_indices.append(i)

    # Identify scissile carbon indices matching scanner.py logic
    scissile_bond_type = enzyme_data.get('scissile_bond_type', 'ester_carbonyl') if enzyme_data else 'ester_carbonyl'
    scissile_indices = []
    if carbon_indices and oxygen_indices:
        c_pos = coords[carbon_indices]
        o_pos = coords[oxygen_indices]
        co_dists = np.linalg.norm(c_pos[:, np.newaxis, :] - o_pos[np.newaxis, :, :], axis=2)
        if scissile_bond_type == 'glycosidic_carbon':
            for ci, c_idx in enumerate(carbon_indices):
                if np.sum(co_dists[ci] <= 1.5) >= 2:
                    scissile_indices.append(c_idx)
        else:
            for ci, c_idx in enumerate(carbon_indices):
                if np.any((co_dists[ci] >= 1.15) & (co_dists[ci] <= 1.30)):
                    scissile_indices.append(c_idx)

    return coords, R_vals, eps_vals, charges, scissile_indices


def _eval_interaction(L_pos, L_R, L_eps, L_q, P_pos, P_R, P_eps, P_q, cutoff=12.0, dielectric=4.0):
    """Fast vectorized pairwise LJ + screened Coulomb interaction energy."""
    diff = L_pos[:, np.newaxis, :] - P_pos[np.newaxis, :, :]
    r = np.linalg.norm(diff, axis=2)
    mask = (r < cutoff) & (r > 0.1)
    if not np.any(mask):
        return 0.0
    li, pi = np.nonzero(mask)
    rv = r[li, pi]
    R_min = L_R[li] + P_R[pi]
    eps_ij = np.sqrt(L_eps[li] * P_eps[pi])
    ratio6 = (R_min / rv) ** 6
    e_lj = float(np.sum(np.minimum(eps_ij * (ratio6 ** 2 - 2.0 * ratio6), 10.0)))

    q_l = L_q[li]
    q_p = P_q[pi]
    qm = (np.abs(q_l) > 1e-4) & (np.abs(q_p) > 1e-4)
    if np.any(qm):
        e_el = float(np.sum(np.clip(
            (332.0637 * q_l[qm] * q_p[qm]) / (dielectric * np.maximum(rv[qm], 1.5)),
            -10.0, 10.0
        )))
    else:
        e_el = 0.0
    return e_lj + e_el


def local_grid_optimize(ligand_mol, enzyme_pdb, enzyme_data, config, grid_range=0.2, step=0.1):
    """
    Translates the ligand coordinates over a small local 3D grid in memory to find
    the translation offset that resolves steric clashes with the enzyme while
    preserving catalytic proximity.
    """
    P_pos, P_R, P_eps, P_q, nuc_coords = _extract_protein_arrays(enzyme_pdb, enzyme_data)
    if len(P_pos) == 0:
        return ligand_mol

    orig_coords, L_R, L_eps, L_q, scissile_indices = _extract_ligand_arrays(ligand_mol, enzyme_data)

    # Pre-filter protein atoms to those within (cutoff + grid_range + margin) of the ligand bbox
    bbox_min = orig_coords.min(axis=0) - (12.0 + grid_range + 1.0)
    bbox_max = orig_coords.max(axis=0) + (12.0 + grid_range + 1.0)
    nearby = np.all((P_pos >= bbox_min) & (P_pos <= bbox_max), axis=1)
    P_pos, P_R, P_eps, P_q = P_pos[nearby], P_R[nearby], P_eps[nearby], P_q[nearby]

    mechanism = enzyme_data.get('mechanism', 'serine_hydrolase') if enzyme_data else 'serine_hydrolase'
    mech_params = config.get('mechanism_params', {}).get(mechanism, {})
    cutoff = mech_params.get(
        'cutoff_distance',
        enzyme_data.get('catalytic_cutoff_override', config['filters'].get('catalytic_cutoff', 4.5))
    )

    def min_cat_dist(coords):
        if len(nuc_coords) == 0 or not scissile_indices:
            return 0.0
        sc_pos = coords[scissile_indices]
        return float(np.min(np.linalg.norm(sc_pos[:, np.newaxis, :] - nuc_coords[np.newaxis, :, :], axis=2)))

    offsets = np.arange(-grid_range, grid_range + step / 2.0, step)
    best_score = _eval_interaction(orig_coords, L_R, L_eps, L_q, P_pos, P_R, P_eps, P_q)
    best_dist = min_cat_dist(orig_coords)
    best_offset = (0.0, 0.0, 0.0)

    for dx in offsets:
        for dy in offsets:
            for dz in offsets:
                if abs(dx) < 1e-5 and abs(dy) < 1e-5 and abs(dz) < 1e-5:
                    continue
                shift = np.array([dx, dy, dz], dtype=np.float64)
                shifted = orig_coords + shift
                dist = min_cat_dist(shifted)
                if dist > (cutoff + 1.5):
                    continue
                score = _eval_interaction(shifted, L_R, L_eps, L_q, P_pos, P_R, P_eps, P_q)
                if score < best_score:
                    best_score = score
                    best_offset = (float(dx), float(dy), float(dz))
                    best_dist = dist

    if best_offset != (0.0, 0.0, 0.0):
        best_mol = Chem.Mol(ligand_mol)
        b_conf = best_mol.GetConformer()
        shift = np.array(best_offset, dtype=np.float64)
        for i in range(best_mol.GetNumAtoms()):
            b_conf.SetAtomPosition(i, orig_coords[i] + shift)
        logger.info(
            f"    Grid Optimizer: Shift ({best_offset[0]:.2f}, {best_offset[1]:.2f}, {best_offset[2]:.2f}) "
            f"improved interaction energy to {best_score:.2f} kcal/mol (dist={best_dist:.2f}A)"
        )
        return best_mol

    logger.info("    Grid Optimizer: No better offset found, keeping original pose.")
    return ligand_mol
