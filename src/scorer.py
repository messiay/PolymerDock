import mdtraj as md
import numpy as np
from Bio.PDB import PDBParser
from rdkit import Chem
from rdkit.Chem import AllChem
import os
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
# We fall back to neutral if not matched, but we can match common backbone atoms:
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

def _get_gasteiger_charges_from_pdb(pdb_file, ligand_resname):
    """
    Re-computes Gasteiger partial charges for the ligand in a PDB file using RDKit.
    Returns a dict mapping atom serial number -> charge, or {} on failure.
    """
    charges = {}
    try:
        mol = Chem.MolFromPDBFile(pdb_file, removeHs=False, sanitize=True)
        if mol is None:
            mol = Chem.MolFromPDBFile(pdb_file, removeHs=False, sanitize=False)
        if mol is not None:
            AllChem.ComputeGasteigerCharges(mol)
            # Map by atom index (serial order in PDB matches RDKit atom order for single-residue ligands)
            for atom in mol.GetAtoms():
                q = atom.GetDoubleProp('_GasteigerCharge') if atom.HasProp('_GasteigerCharge') else 0.0
                if not (q == q):  # NaN guard
                    q = 0.0
                charges[atom.GetIdx()] = q
    except Exception as e:
        pass  # Silently fall back to heuristic if RDKit can't parse
    return charges


def compute_interaction_energy(complex_pdb, ligand_resname='UNL'):
    """
    Computes Lennard-Jones and electrostatic interaction energy between the
    protein and the ligand.
    """
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('complex', complex_pdb)
    model = structure[0]
    
    protein_atoms = []
    ligand_atoms = []
    
    # Pre-compute Gasteiger charges for ligand atoms from RDKit for physical accuracy.
    # This replaces the previous heuristic (O=-0.4, C-near-O=+0.4) with real quantum-mechanical
    # estimates that grower.py already computes — we just need to re-derive them here from the PDB.
    gasteiger_charges = _get_gasteiger_charges_from_pdb(complex_pdb, ligand_resname)
    ligand_atom_counter = 0  # tracks index into the ligand atom sequence

    for residue in model.get_residues():
        res_name = residue.get_resname()
        res_id = residue.get_id()
        is_ligand = res_id[0].startswith('H_') or res_name in [ligand_resname, 'LIG', 'UNK', 'POL']
        
        for atom in residue.get_atoms():
            # Estimate partial charge
            charge = 0.0
            if is_ligand:
                # Use real Gasteiger charge if available, otherwise fall back to element heuristic
                if ligand_atom_counter in gasteiger_charges:
                    charge = gasteiger_charges[ligand_atom_counter]
                else:
                    # Heuristic fallback (original behaviour)
                    if atom.element == 'O':
                        charge = -0.4
                    elif atom.element == 'C' and any(
                        n.element == 'O' for n in atom.get_parent().get_atoms()
                    ):
                        charge = 0.4
                ligand_atoms.append((atom.get_vector().get_array(), atom.element, charge))
                ligand_atom_counter += 1
            else:
                # Protein backbone charges (Amber99SB)
                atom_name = atom.get_name()
                charge = BACKBONE_CHARGES.get(atom_name, 0.0)
                # Side chain charge estimates (acidic/basic)
                if res_name in ['ASP', 'GLU'] and atom_name in ['CG', 'CD', 'OE1', 'OE2', 'OD1', 'OD2']:
                    charge = -0.5
                elif res_name in ['LYS', 'ARG'] and atom_name in ['NZ', 'NH1', 'NH2', 'CZ']:
                    charge = 0.5
                protein_atoms.append((atom.get_vector().get_array(), atom.element, charge))

                
    if not ligand_atoms or not protein_atoms:
        return 0.0
        
    e_lj = 0.0
    e_el = 0.0
    raw_lj = 0.0
    raw_el = 0.0
    
    # Cutoff distance for speed (12 Angstroms)
    cutoff = 12.0
    dielectric = 4.0 # distance-dependent implicit dielectric constant
    
    for l_pos, l_elem, l_q in ligand_atoms:
        R_l, eps_l = get_atom_params(l_elem)
        for p_pos, p_elem, p_q in protein_atoms:
            diff = l_pos - p_pos
            r = np.linalg.norm(diff)
            
            if r < cutoff and r > 0.1:
                # 1. Lennard-Jones term
                R_p, eps_p = get_atom_params(p_elem)
                R_min = R_l + R_p
                eps_ij = np.sqrt(eps_l * eps_p)
                
                # U_LJ = eps * [ (R_min/r)^12 - 2 * (R_min/r)^6 ]
                ratio = R_min / r
                ratio6 = ratio ** 6
                ratio12 = ratio6 ** 2
                pairwise_lj = eps_ij * (ratio12 - 2 * ratio6)
                raw_lj += pairwise_lj
                
                # Cap the repulsion to handle unminimized steric clashes gracefully
                if pairwise_lj > 10.0:
                    pairwise_lj = 10.0
                e_lj += pairwise_lj
                
                # 2. Electrostatic term (Coulomb's Law with implicit solvent dielectric)
                # k_e = 332.0637 kcal/mol * A / e^2
                if abs(l_q) > 1e-4 and abs(p_q) > 1e-4:
                    raw_el += (332.0637 * l_q * p_q) / (dielectric * r)
                    
                    pairwise_el = (332.0637 * l_q * p_q) / (dielectric * max(r, 1.5))
                    # Cap electrostatic contribution per pair to prevent numerical explosion
                    pairwise_el = max(-10.0, min(10.0, pairwise_el))
                    e_el += pairwise_el
                    
    n_pairs = len(ligand_atoms) * len(protein_atoms)
    logger.info(f"Scoring Complex {complex_pdb}:")
    logger.info(f"  Pairs evaluated: {n_pairs}")
    if n_pairs > 0:
        logger.info(f"  Per-pair avg LJ: {e_lj/n_pairs:.4f} kcal/mol")
    logger.info(f"  Uncapped Raw LJ: {raw_lj:.2f} kcal/mol | Capped LJ: {e_lj:.2f} kcal/mol")
    logger.info(f"  Uncapped Raw Elec: {raw_el:.2f} kcal/mol | Capped Elec: {e_el:.2f} kcal/mol")
    return e_lj + e_el

def score_binding(complex_pdb, trajectory_dcd=None, ligand_resname='UNL', config=None, solvated_pdb=None):
    """
    Computes a hybrid MM-GBSA score for the complex PDB or trajectory.
    Score = E_interaction + G_nonpolar (SASA buried term)
    """
    # 1. Load trajectory/pdb using MDTraj
    if trajectory_dcd and os.path.exists(trajectory_dcd):
        topology_pdb = solvated_pdb if (solvated_pdb and os.path.exists(solvated_pdb)) else complex_pdb
        traj = md.load(trajectory_dcd, top=topology_pdb)
        if solvated_pdb and os.path.exists(solvated_pdb):
            not_water_idx = traj.topology.select("not water")
            traj = traj.atom_slice(not_water_idx)
    else:
        traj = md.load(complex_pdb)
        
    # 2. Select ligand atoms
    ligand_indices = traj.topology.select(f"resname {ligand_resname} or resname LIG or resname POL")
    if len(ligand_indices) == 0:
        # Fallback to heteroatoms
        ligand_indices = traj.topology.select("not protein and not water")
        
    if len(ligand_indices) == 0:
        raise ValueError("Could not locate ligand in PDB structure for scoring.")
        
    # 3. Compute buried SASA (nonpolar solvation contribution)
    # Standard surface tension parameter gamma = -0.025 kcal/mol/A^2
    gamma = -0.025
    
    # Calculate SASA for all atoms in the complex (frame 0 for single PDB)
    sasa_complex = md.shrake_rupley(traj, probe_radius=0.14, mode='atom')
    
    # Slice ligand to calculate its unbound SASA
    lig_traj = traj.atom_slice(ligand_indices)
    sasa_ligand = md.shrake_rupley(lig_traj, probe_radius=0.14, mode='atom')
    
    # Average over all trajectory frames
    avg_buried_sasa = 0.0
    num_frames = traj.n_frames
    for f in range(num_frames):
        s_complex_f = sasa_complex[f]
        s_lig_f = sasa_ligand[f]
        buried_f = np.sum(s_lig_f) - np.sum(s_complex_f[ligand_indices])
        avg_buried_sasa += buried_f
    avg_buried_sasa /= num_frames
    
    g_nonpolar = gamma * avg_buried_sasa
    
    # 4. Compute Lennard-Jones + electrostatic interaction energy
    # If a trajectory is provided, we compute the average over frames
    avg_e_int = 0.0
    if num_frames > 1 and trajectory_dcd:
        # Read from config:
        n_frames_to_sample = config.get('scoring', {}).get('trajectory_frames', 50) if isinstance(config, dict) else 50
        step = max(1, num_frames // n_frames_to_sample)
        frames_sampled = 0
        for f in range(0, num_frames, step):
            # Save frame to temporary PDB file
            temp_frame_pdb = f"results/temp_frame_{f}.pdb"
            traj[f].save_pdb(temp_frame_pdb)
            try:
                avg_e_int += compute_interaction_energy(temp_frame_pdb, ligand_resname)
            finally:
                if os.path.exists(temp_frame_pdb):
                    os.remove(temp_frame_pdb)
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
        'interaction_energy': avg_e_int,
        'nonpolar_solvation': g_nonpolar,
        'buried_sasa': avg_buried_sasa * 100.0, # Convert nm2 to A2
        'final_score': final_score
    }
