import mdtraj as md
import numpy as np
from Bio.PDB import PDBParser
from rdkit import Chem
from rdkit.Chem import AllChem
import os
import tempfile
import logging

logger = logging.getLogger('simdock')

# Standard Amber vdW parameters (R_min/2 in Angstroms, epsilon in kcal/mol)
VDW_PARAMS = {
    'H': (1.0, 0.0157),
    'C': (1.9, 0.1094),
    'N': (1.8, 0.1700),
    'O': (1.6, 0.2100),
    'S': (2.0, 0.2500),
    'P': (2.1, 0.2000),
    'DEFAULT': (2.0, 0.1500)
}

# Standard amino acid atom partial charges (Amber99SB)
BACKBONE_CHARGES = {
    'N': -0.4157,
    'H': 0.2719,
    'CA': 0.0337,
    'HA': 0.0823,
    'C': 0.5973,
    'O': -0.5679
}

def get_atom_params(atom_symbol):
    """
    Returns (R_min_half, epsilon) for an atom symbol.
    """
    sym = atom_symbol.upper()
    return VDW_PARAMS.get(sym, VDW_PARAMS['DEFAULT'])

SOLVENT_ION_RESNAMES = {'HOH', 'WAT', 'NA', 'CL', 'K', 'MG', 'CA', 'ZN', 'Na', 'Cl'}

def _get_gasteiger_charges_from_pdb(pdb_file, ligand_resname):
    """
    Extracts only the ligand atoms from a complex PDB file and computes Gasteiger
    partial charges using RDKit. Returns a dict mapping ligand atom index (0..N-1)
    -> partial charge, or {} on failure.
    """
    charges = {}
    ligand_resnames = {ligand_resname, 'UNL', 'LIG', 'UNK', 'POL'}
    try:
        ligand_lines = []
        ligand_serials = set()
        with open(pdb_file, 'r') as f:
            for line in f:
                if line.startswith(("ATOM", "HETATM")):
                    resn = line[17:20].strip()
                    if resn in SOLVENT_ION_RESNAMES:
                        continue
                    if line.startswith("HETATM") or resn in ligand_resnames:
                        ligand_lines.append(line)
                        try:
                            ligand_serials.add(int(line[6:11]))
                        except ValueError:
                            pass
                elif line.startswith("CONECT") and ligand_serials:
                    try:
                        first_serial = int(line[6:11])
                        if first_serial in ligand_serials:
                            ligand_lines.append(line)
                    except ValueError:
                        pass

        if not ligand_lines:
            return charges

        ligand_pdb_block = "".join(ligand_lines) + "END\n"
        mol = Chem.MolFromPDBBlock(ligand_pdb_block, removeHs=False, sanitize=True)
        if mol is None:
            mol = Chem.MolFromPDBBlock(ligand_pdb_block, removeHs=False, sanitize=False)
        if mol is not None:
            AllChem.ComputeGasteigerCharges(mol)
            for atom in mol.GetAtoms():
                q = atom.GetDoubleProp('_GasteigerCharge') if atom.HasProp('_GasteigerCharge') else 0.0
                if not np.isfinite(q):  # NaN/Inf guard
                    q = 0.0
                charges[atom.GetIdx()] = float(q)
    except Exception:
        pass  # Fall back to element heuristic if RDKit cannot parse ligand block
    return charges


def compute_interaction_energy(complex_pdb, ligand_resname='UNL'):
    """
    Computes empirical pairwise Lennard-Jones and dielectric-screened electrostatic
    interaction energy between the protein and the ligand (vectorized with NumPy).
    """
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('complex', complex_pdb)
    model = structure[0]
    
    protein_coords, protein_R, protein_eps, protein_q = [], [], [], []
    ligand_coords, ligand_R, ligand_eps, ligand_q = [], [], [], []
    
    gasteiger_charges = _get_gasteiger_charges_from_pdb(complex_pdb, ligand_resname)
    ligand_atom_counter = 0

    for residue in model.get_residues():
        res_name = residue.get_resname()
        if res_name.strip() in SOLVENT_ION_RESNAMES:
            continue
        res_id = residue.get_id()
        is_ligand = res_id[0].startswith('H_') or res_name in [ligand_resname, 'LIG', 'UNK', 'POL']
        
        for atom in residue.get_atoms():
            pos = atom.get_vector().get_array()
            R_val, eps_val = get_atom_params(atom.element)
            charge = 0.0
            if is_ligand:
                if ligand_atom_counter in gasteiger_charges:
                    charge = gasteiger_charges[ligand_atom_counter]
                else:
                    if atom.element == 'O':
                        charge = -0.4
                    elif atom.element == 'C' and any(
                        n.element == 'O' for n in atom.get_parent().get_atoms()
                    ):
                        charge = 0.4
                ligand_coords.append(pos)
                ligand_R.append(R_val)
                ligand_eps.append(eps_val)
                ligand_q.append(charge)
                ligand_atom_counter += 1
            else:
                atom_name = atom.get_name()
                charge = BACKBONE_CHARGES.get(atom_name, 0.0)
                if res_name in ['ASP', 'GLU'] and atom_name in ['CG', 'CD', 'OE1', 'OE2', 'OD1', 'OD2']:
                    charge = -0.5
                elif res_name in ['LYS', 'ARG'] and atom_name in ['NZ', 'NH1', 'NH2', 'CZ']:
                    charge = 0.5
                protein_coords.append(pos)
                protein_R.append(R_val)
                protein_eps.append(eps_val)
                protein_q.append(charge)

    if not ligand_coords or not protein_coords:
        return 0.0

    L_pos = np.asarray(ligand_coords, dtype=np.float64)
    P_pos = np.asarray(protein_coords, dtype=np.float64)
    L_R = np.asarray(ligand_R, dtype=np.float64)
    P_R = np.asarray(protein_R, dtype=np.float64)
    L_eps = np.asarray(ligand_eps, dtype=np.float64)
    P_eps = np.asarray(protein_eps, dtype=np.float64)
    L_q = np.asarray(ligand_q, dtype=np.float64)
    P_q = np.asarray(protein_q, dtype=np.float64)

    cutoff = 12.0
    dielectric = 4.0  # implicit solvent dielectric constant

    # Pairwise distance matrix (N_lig, N_prot)
    diff = L_pos[:, np.newaxis, :] - P_pos[np.newaxis, :, :]
    r = np.linalg.norm(diff, axis=2)

    mask = (r < cutoff) & (r > 0.1)
    if not np.any(mask):
        return 0.0

    lig_idx, prot_idx = np.nonzero(mask)
    r_valid = r[lig_idx, prot_idx]

    # 1. Lennard-Jones term: U_LJ = eps * [(R_min/r)^12 - 2*(R_min/r)^6]
    R_min = L_R[lig_idx] + P_R[prot_idx]
    eps_ij = np.sqrt(L_eps[lig_idx] * P_eps[prot_idx])
    ratio6 = (R_min / r_valid) ** 6
    pairwise_lj = eps_ij * (ratio6 ** 2 - 2.0 * ratio6)
    raw_lj = float(np.sum(pairwise_lj))
    e_lj = float(np.sum(np.minimum(pairwise_lj, 10.0)))

    # 2. Electrostatic term: Coulomb's Law with implicit solvent dielectric
    q_l = L_q[lig_idx]
    q_p = P_q[prot_idx]
    q_mask = (np.abs(q_l) > 1e-4) & (np.abs(q_p) > 1e-4)
    if np.any(q_mask):
        q_prod = 332.0637 * q_l[q_mask] * q_p[q_mask]
        r_q = r_valid[q_mask]
        raw_el = float(np.sum(q_prod / (dielectric * r_q)))
        pairwise_el = np.clip(q_prod / (dielectric * np.maximum(r_q, 1.5)), -10.0, 10.0)
        e_el = float(np.sum(pairwise_el))
    else:
        raw_el = 0.0
        e_el = 0.0

    n_pairs = len(L_pos) * len(P_pos)
    logger.info(f"Scoring Complex {complex_pdb}:")
    logger.info(f"  Pairs evaluated: {n_pairs}")
    if n_pairs > 0:
        logger.info(f"  Per-pair avg LJ: {e_lj/n_pairs:.4f} kcal/mol")
    logger.info(f"  Uncapped Raw LJ: {raw_lj:.2f} kcal/mol | Capped LJ: {e_lj:.2f} kcal/mol")
    logger.info(f"  Uncapped Raw Elec: {raw_el:.2f} kcal/mol | Capped Elec: {e_el:.2f} kcal/mol")
    return e_lj + e_el

def score_binding(complex_pdb, trajectory_dcd=None, ligand_resname='UNL', config=None, solvated_pdb=None):
    """
    Computes an empirical MM/SASA binding score (Lennard-Jones + screened Coulomb
    + nonpolar buried SASA solvation) for a complex PDB or MD trajectory.
    Score = E_interaction + G_nonpolar
    """
    # 1. Load trajectory/pdb using MDTraj
    if trajectory_dcd and os.path.exists(trajectory_dcd):
        topology_pdb = solvated_pdb if (solvated_pdb and os.path.exists(solvated_pdb)) else complex_pdb
        traj = md.load(trajectory_dcd, top=topology_pdb)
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
                    logger.warning(f"PBC image_molecules failed in scorer ({img_err}); continuing without re-imaging.")
            dry_idx = traj.topology.select("not water and not (resname NA or resname CL or resname K or resname Na or resname Cl)")
            traj = traj.atom_slice(dry_idx)
    else:
        traj = md.load(complex_pdb)
        
    # 2. Select ligand atoms
    ligand_indices = traj.topology.select(f"resname {ligand_resname} or resname LIG or resname POL")
    if len(ligand_indices) == 0:
        ligand_indices = traj.topology.select("not protein and not water")
        
    if len(ligand_indices) == 0:
        raise ValueError("Could not locate ligand in PDB structure for scoring.")
        
    # 3. Compute buried SASA (nonpolar solvation contribution)
    # md.shrake_rupley returns areas in nm^2; convert to A^2 (x100) before applying gamma (kcal/mol/A^2).
    gamma = -0.025  # kcal / (mol * A^2)
    
    sasa_complex = md.shrake_rupley(traj, probe_radius=0.14, mode='atom')
    lig_traj = traj.atom_slice(ligand_indices)
    sasa_ligand = md.shrake_rupley(lig_traj, probe_radius=0.14, mode='atom')
    
    avg_buried_sasa_nm2 = 0.0
    num_frames = traj.n_frames
    for f in range(num_frames):
        buried_f = np.sum(sasa_ligand[f]) - np.sum(sasa_complex[f][ligand_indices])
        avg_buried_sasa_nm2 += buried_f
    avg_buried_sasa_nm2 /= num_frames
    avg_buried_sasa_A2 = float(avg_buried_sasa_nm2 * 100.0)
    
    g_nonpolar = gamma * avg_buried_sasa_A2
    
    # 4. Compute Lennard-Jones + electrostatic interaction energy
    avg_e_int = 0.0
    if num_frames > 1 and trajectory_dcd:
        n_frames_to_sample = config.get('scoring', {}).get('trajectory_frames', 50) if isinstance(config, dict) else 50
        step = max(1, num_frames // n_frames_to_sample)
        frames_sampled = 0
        for f in range(0, num_frames, step):
            with tempfile.NamedTemporaryFile(suffix='.pdb', delete=False) as tf:
                temp_frame_pdb = tf.name
            try:
                traj[f].save_pdb(temp_frame_pdb)
                avg_e_int += compute_interaction_energy(temp_frame_pdb, ligand_resname)
            finally:
                if os.path.exists(temp_frame_pdb):
                    try:
                        os.remove(temp_frame_pdb)
                    except OSError:
                        pass
            frames_sampled += 1
        avg_e_int /= frames_sampled
    else:
        avg_e_int = compute_interaction_energy(complex_pdb, ligand_resname)
        
    # Final score (lower is better binding)
    final_score = avg_e_int + g_nonpolar
    if final_score < -300.0:
        logger.warning(f"Score {final_score:.1f} is suspiciously large.")
        logger.warning("Check for unminimized clashes or double-counted pairs.")
    return {
        'interaction_energy': float(avg_e_int),
        'nonpolar_solvation': float(g_nonpolar),
        'buried_sasa': avg_buried_sasa_A2,
        'final_score': float(final_score)
    }
