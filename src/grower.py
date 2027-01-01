import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem
from Bio.PDB import PDBParser
import os
import logging

# Suppress the high-volume "Molecule does not have explicit Hs" UFF warning —
# we intentionally work with heavy-atom-only mols during growth; AddHs is done
# only at the final validation stage.
rdBase.DisableLog('rdApp.warning')

logger = logging.getLogger('simdock')


def get_enzyme_coords(enzyme_pdb):
    """
    Extracts all atom coordinates from the enzyme PDB to use for clash checking.
    """
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('enzyme', enzyme_pdb)
    coords = []
    for atom in structure.get_atoms():
        coords.append(atom.get_vector().get_array())
    return np.array(coords)

def find_heavy_linking_atoms(mol, linkage_type='ester'):
    """
    Finds the head carbon and tail linking atom in a heavy-atom-only molecule
    based on the linkage type.
    """
    LINKAGE_PATTERNS = {
        'ester': ('[CX3](=O)[OX2]', 2),
        'amide': ('[CX3](=O)[NX3]', 2),
        'glycosidic': ('[OX2]', 0),
    }
    
    tail_idx = None
    if linkage_type in LINKAGE_PATTERNS:
        pattern, match_idx = LINKAGE_PATTERNS[linkage_type]
        pat = Chem.MolFromSmarts(pattern)
        matches = mol.GetSubstructMatches(pat)
        if matches:
            for match in matches:
                idx = match[match_idx]
                if mol.GetAtomWithIdx(idx).GetDegree() == 1:
                    tail_idx = idx
                    break
                    
    if tail_idx is None:
        tail_idx = mol.GetNumAtoms() - 1
        
    # Find head: Carbon with radical electrons (or fallback to first Carbon)
    head_idx = 0
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == 'C' and atom.GetNumRadicalElectrons() > 0:
            head_idx = atom.GetIdx()
            break
    if head_idx == 0:
        # Fallback consistent with builder.py:
        # Try to find a carbon that is not the tail atom
        for atom in mol.GetAtoms():
            if atom.GetSymbol() == 'C' and atom.GetIdx() != tail_idx:
                head_idx = atom.GetIdx()
                break
            
    return head_idx, tail_idx

def find_active_tail(mol, linkage_type='ester'):
    """
    Dynamically finds the active tail atom (degree 1) in the growing polymer chain.
    """
    LINKAGE_PATTERNS = {
        'ester': ('[CX3](=O)[OX2]', 2),
        'amide': ('[CX3](=O)[NX3]', 2),
        'glycosidic': ('[OX2]', 0),
    }
    
    if linkage_type in LINKAGE_PATTERNS:
        pattern, match_idx = LINKAGE_PATTERNS[linkage_type]
        pat = Chem.MolFromSmarts(pattern)
        matches = mol.GetSubstructMatches(pat)
        for match in matches:
            idx = match[match_idx]
            if mol.GetAtomWithIdx(idx).GetDegree() == 1:
                return idx
    # Fallback to the last atom
    return mol.GetNumAtoms() - 1

# Standard equilibrium bond lengths for each linkage type (Angstroms)
LINKAGE_BOND_LENGTHS = {
    'ester':      1.43,  # O-C(=O) single bond (legacy path)
    'amide':      1.34,  # N-C(=O) single bond (partial double-bond character)
    'glycosidic': 1.43,  # O-C glycosidic single bond
}

CONDENSATION_BOND_LENGTHS = {
    'ester': 1.34,  # acyl C(=O)-O ester single bond
    'amide': 1.33,  # acyl C(=O)-N amide bond
}


def find_condensation_atoms(mol, linkage_type='ester'):
    """
    Identifies (head_nuc_idx, acyl_c_idx, leaving_oh_idx) in a heavy-atom-only
    monomer or growing polymer chain for condensation polymerization.
    Returns None if not applicable.
    """
    acid_pat = Chem.MolFromSmarts('[CX3](=O)[OX2D1]')
    acid_matches = mol.GetSubstructMatches(acid_pat)
    if not acid_matches:
        return None

    # Use the last terminal -COOH match so growth always extends from the active tail
    acyl_c_idx, _, leaving_oh_idx = acid_matches[-1]
    acid_o_indices = {m[2] for m in acid_matches}

    head_idx = None
    if linkage_type == 'ester':
        oh_pat = Chem.MolFromSmarts('[OX2D1]')
        for m in mol.GetSubstructMatches(oh_pat):
            o_idx = m[0]
            if o_idx in acid_o_indices:
                continue
            atom = mol.GetAtomWithIdx(o_idx)
            # Exclude carbonyl oxygens and acid oxygens
            if any(
                b.GetBondType() == Chem.BondType.DOUBLE
                for b in atom.GetBonds()
            ):
                continue
            if not any(
                nbr.GetSymbol() == 'C' and any(
                    b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(nbr).GetSymbol() == 'O'
                    for b in nbr.GetBonds()
                )
                for nbr in atom.GetNeighbors()
            ):
                head_idx = o_idx
                break
    elif linkage_type == 'amide':
        amine_pat = Chem.MolFromSmarts('[NX3D1;!$(NC=O)]')
        matches = mol.GetSubstructMatches(amine_pat)
        if matches:
            head_idx = matches[0][0]

    if head_idx is None:
        return None
    return head_idx, acyl_c_idx, leaving_oh_idx


def attach_condensation_at_angle(current_mol, monomer_mol, angle, acyl_c_idx, leaving_oh_idx, head_idx, linkage_type='ester'):
    """
    Condensation-attaches monomer_mol to current_mol: removes leaving -OH on
    acyl_c_idx, aligns incoming nucleophilic head_idx along the C(=O)->OH vector
    at equilibrium bond length, rotates by torsion `angle`, and locally UFF-minimizes
    only the newly attached monomer while freezing parent heavy atoms.
    """
    current = Chem.RWMol(current_mol)
    monomer = Chem.Mol(monomer_mol)

    n1 = current.GetNumAtoms()
    n2 = monomer.GetNumAtoms()

    conf1 = current.GetConformer()
    conf2 = monomer.GetConformer()

    P_acyl = np.array(conf1.GetAtomPosition(acyl_c_idx))
    P_oh = np.array(conf1.GetAtomPosition(leaving_oh_idx))
    P_head = np.array(conf2.GetAtomPosition(head_idx))

    v = P_oh - P_acyl
    norm_v = np.linalg.norm(v)
    u = np.array([1.0, 0.0, 0.0]) if norm_v < 1e-5 else (v / norm_v)

    d = CONDENSATION_BOND_LENGTHS.get(linkage_type, 1.34)
    P_head_new = P_acyl + d * u

    translation = P_head_new - P_head
    for i in range(n2):
        conf2.SetAtomPosition(i, np.array(conf2.GetAtomPosition(i)) + translation)

    theta = np.radians(angle)
    cos_t, sin_t = np.cos(theta), np.sin(theta)
    ux, uy, uz = u
    cross_matrix = np.array([
        [0.0, -uz, uy],
        [uz, 0.0, -ux],
        [-uy, ux, 0.0]
    ])
    R = cos_t * np.eye(3) + sin_t * cross_matrix + (1 - cos_t) * np.outer(u, u)

    for i in range(n2):
        pos = np.array(conf2.GetAtomPosition(i))
        conf2.SetAtomPosition(i, R.dot(pos - P_acyl) + P_acyl)

    current.InsertMol(monomer)
    new_head_idx = head_idx + n1
    current.AddBond(acyl_c_idx, new_head_idx, Chem.BondType.SINGLE)
    current.RemoveAtom(leaving_oh_idx)

    # Clear implicit-H freeze flags if any & ensure clean valence
    candidate = current.GetMol()
    try:
        mol_opt = Chem.Mol(candidate)
        mol_opt.UpdatePropertyCache(strict=False)
        Chem.FastFindRings(mol_opt)
        ff = AllChem.UFFGetMoleculeForceField(mol_opt)
        if ff:
            # Parent atoms after removing leaving_oh_idx occupy indices 0..(n1 - 2)
            for i in range(n1 - 1):
                ff.AddFixedPoint(i)
            ff.Minimize(maxIts=300)
        candidate = mol_opt
    except Exception:
        return None

    try:
        Chem.SanitizeMol(candidate)
    except Exception:
        return None
    return candidate

def attach_at_angle(current_mol, monomer_mol, angle, tail_idx, head_idx, linkage_type='ester'):
    """
    Attaches monomer_mol to current_mol at a specified torsion angle around the new bond,
    and performs a local UFF minimization to relax connection bond lengths and angles.
    """
    current = Chem.RWMol(current_mol)
    monomer = Chem.Mol(monomer_mol)
    
    n1 = current.GetNumAtoms()
    n2 = monomer.GetNumAtoms()
    
    # 1. Calculate positions for alignment
    conf1 = current.GetConformer()
    conf2 = monomer.GetConformer()
    
    P_tail = np.array(conf1.GetAtomPosition(tail_idx))
    P_head = np.array(conf2.GetAtomPosition(head_idx))
    
    # Find the atom bonded to the tail in current (carbonyl carbon)
    tail_atom = current.GetAtomWithIdx(tail_idx)
    neighbors = tail_atom.GetNeighbors()
    if not neighbors:
        raise ValueError("Tail atom has no neighbors to determine bond direction.")
    P_carbonyl = np.array(conf1.GetAtomPosition(neighbors[0].GetIdx()))
    
    # Direction vector extending from carbonyl C through tail O
    v = P_tail - P_carbonyl
    norm_v = np.linalg.norm(v)
    if norm_v < 1e-5:
        u = np.array([1.0, 0.0, 0.0])
    else:
        u = v / norm_v
        
    # Use the correct equilibrium bond length for the linkage type
    d = LINKAGE_BOND_LENGTHS.get(linkage_type, 1.43)
    P_head_new = P_tail + d * u
    
    # 2. Translate monomer to align head with P_head_new
    translation = P_head_new - P_head
    for i in range(n2):
        pos = np.array(conf2.GetAtomPosition(i))
        new_pos = pos + translation
        conf2.SetAtomPosition(i, new_pos)
        
    # 3. Rotate monomer around the new bond axis (u) passing through P_tail by the specified angle
    theta = np.radians(angle)
    cos_t = np.cos(theta)
    sin_t = np.sin(theta)
    ux, uy, uz = u
    
    cross_matrix = np.array([
        [0.0, -uz, uy],
        [uz, 0.0, -ux],
        [-uy, ux, 0.0]
    ])
    outer_matrix = np.outer(u, u)
    R = cos_t * np.eye(3) + sin_t * cross_matrix + (1 - cos_t) * outer_matrix
    
    for i in range(n2):
        pos = np.array(conf2.GetAtomPosition(i))
        pos_rel = pos - P_tail
        pos_rot = R.dot(pos_rel)
        new_pos = pos_rot + P_tail
        conf2.SetAtomPosition(i, new_pos)
        
    # 4. Combine molecules and form bond
    current.InsertMol(monomer)
    new_head_idx = head_idx + n1
    
    current.AddBond(tail_idx, new_head_idx, Chem.BondType.SINGLE)
    
    # Clean up radical electrons and set no implicit Hs on the connected oxygen
    current.GetAtomWithIdx(tail_idx).SetNumRadicalElectrons(0)
    current.GetAtomWithIdx(tail_idx).SetNoImplicit(True)
    current.GetAtomWithIdx(new_head_idx).SetNumRadicalElectrons(0)
    
    candidate = current.GetMol()
    
    # 5. Local UFF minimization to relax the newly formed bond geometry
    try:
        mol_opt = Chem.Mol(candidate)
        mol_opt.UpdatePropertyCache(strict=False)
        Chem.FastFindRings(mol_opt)
        ff = AllChem.UFFGetMoleculeForceField(mol_opt)
        if ff:
            # Freeze the entire parent polymer (indices 0 to n1-1)
            for i in range(n1):
                ff.AddFixedPoint(i)
            # Minimize the newly attached monomer coordinates
            ff.Minimize(maxIts=300)
        candidate = mol_opt
    except Exception:
        return None
        
    try:
        Chem.SanitizeMol(candidate, sanitizeOps=Chem.SANITIZE_ALL ^ Chem.SANITIZE_ADJUSTHS)
    except Exception:
        return None
        
    return candidate

def check_clash(candidate_mol, new_atoms_range, enzyme_coords, config):
    """
    Checks if any of the newly added monomer atoms clash with either the enzyme
    or the rest of the growing polymer chain.
    """
    clash_threshold_enzyme = config['growth'].get('clash_threshold', 0.5)
    clash_threshold_self = 0.8 # internal polymer clash limit
    
    conf = candidate_mol.GetConformer()
    new_coords = np.array([conf.GetAtomPosition(i) for i in new_atoms_range])
    
    # Check clashes with enzyme
    if len(enzyme_coords) > 0:
        dists_enzyme = np.linalg.norm(new_coords[:, np.newaxis, :] - enzyme_coords[np.newaxis, :, :], axis=2)
        if np.any(dists_enzyme < clash_threshold_enzyme):
            return True
            
    # Check clashes with the rest of the polymer
    old_atoms_count = new_atoms_range[0]
    if old_atoms_count > 0:
        old_coords = np.array([conf.GetAtomPosition(i) for i in range(old_atoms_count)])
        
        bonded = {}
        for bond in candidate_mol.GetBonds():
            i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            bonded[(i, j)] = True
            bonded[(j, i)] = True
            
        for idx_new, i in enumerate(new_atoms_range):
            for j in range(old_atoms_count):
                if not bonded.get((i, j), False):
                    dist = np.linalg.norm(new_coords[idx_new] - old_coords[j])
                    if dist < clash_threshold_self:
                        return True
                        
    return False

def score_energy(candidate_mol):
    """
    Computes a quick energy score for the candidate conformer using UFF force field.
    """
    try:
        mol_copy = Chem.Mol(candidate_mol)
        mol_copy.UpdatePropertyCache(strict=False)
        Chem.FastFindRings(mol_copy)
        ff = AllChem.UFFGetMoleculeForceField(mol_copy)
        if ff:
            return ff.CalcEnergy()
    except Exception:
        pass
    return float('inf')

def optimize_hydrogens(mol):
    """
    Optimizes only the hydrogen atom positions using UFF while freezing heavy atoms.
    """
    try:
        Chem.FastFindRings(mol)
        ff = AllChem.UFFGetMoleculeForceField(mol)
        if ff:
            for i in range(mol.GetNumAtoms()):
                if mol.GetAtomWithIdx(i).GetAtomicNum() > 1: # Heavy atom
                    ff.AddFixedPoint(i)
            ff.Minimize(maxIts=500)
    except Exception:
        pass

def grow_polymer(anchor_pose, monomer_smiles, chain_length, enzyme_pdb, config, linkage_type='ester'):
    """
    Sequentially grows the anchor pose to the target chain length using
    torsion-sampling and energy scoring.
    Automatically uses exact condensation chemistry for closed-shell ester/amide
    monomers, and retains the legacy radical path for backward compatibility.
    """
    # 1. Strip hydrogens from the anchor pose to work with heavy atoms
    current = Chem.RemoveHs(anchor_pose)
    num_anchor_heavy = current.GetNumAtoms()

    # 2. Prepare 3D monomer template (heavy atoms only)
    monomer_unit = Chem.MolFromSmiles(monomer_smiles)
    if monomer_unit is None:
        raise ValueError(f"Invalid monomer SMILES: {monomer_smiles}")
    has_radical = any(a.GetNumRadicalElectrons() > 0 for a in monomer_unit.GetAtoms())

    monomer_3d = Chem.Mol(monomer_unit)
    AllChem.EmbedMolecule(monomer_3d, randomSeed=42)
    AllChem.UFFOptimizeMolecule(monomer_3d)
    monomer_3d = Chem.RemoveHs(monomer_3d)
    num_monomer_atoms = monomer_3d.GetNumAtoms()

    # Detect whether exact condensation growth applies
    cond_atoms = None
    if not has_radical and linkage_type in ('ester', 'amide'):
        cond_atoms = find_condensation_atoms(monomer_3d, linkage_type=linkage_type)
    use_condensation = cond_atoms is not None

    # Load enzyme coordinates
    enzyme_coords = get_enzyme_coords(enzyme_pdb)

    num_samples = config['growth'].get('rotation_samples', 36)
    angles = np.linspace(0, 360, num_samples, endpoint=False)

    if use_condensation:
        monomer_head_idx, _, _ = cond_atoms
        # Each condensed unit contributes (num_monomer_atoms - 1) heavy atoms + 1 terminal -OH
        current_monomers = max(
            1, int(round((num_anchor_heavy - 1) / float(max(1, num_monomer_atoms - 1))))
        )
        steps_needed = max(0, chain_length - current_monomers)
        for step in range(1, steps_needed + 1):
            cur_cond = find_condensation_atoms(current, linkage_type=linkage_type)
            if cur_cond is None:
                # Fallback: locate any terminal carboxylic acid
                acid_pat = Chem.MolFromSmarts('[CX3](=O)[OX2D1]')
                acid_matches = current.GetSubstructMatches(acid_pat)
                if not acid_matches:
                    logger.warning(f"Condensation growth failed at step {step}: no terminal -COOH found.")
                    return None
                active_acyl_c, _, active_leaving_oh = acid_matches[-1]
            else:
                _, active_acyl_c, active_leaving_oh = cur_cond

            n_current = current.GetNumAtoms()
            new_atoms_range = range(n_current - 1, n_current - 1 + num_monomer_atoms)

            candidates = []
            for angle in angles:
                candidate = attach_condensation_at_angle(
                    current, monomer_3d, angle, active_acyl_c, active_leaving_oh,
                    monomer_head_idx, linkage_type=linkage_type
                )
                if candidate is not None and not check_clash(candidate, new_atoms_range, enzyme_coords, config):
                    candidates.append((candidate, score_energy(candidate)))

            if not candidates:
                logger.warning(f"Growth failed at step {step}: No clash-free conformations found.")
                return None

            current = min(candidates, key=lambda x: x[1])[0]
    else:
        # Legacy radical / generic path
        monomer_head_idx, _ = find_heavy_linking_atoms(monomer_3d, linkage_type=linkage_type)
        current_monomers = max(1, int(round(num_anchor_heavy / float(num_monomer_atoms))))
        steps_needed = max(0, chain_length - current_monomers)
        for step in range(1, steps_needed + 1):
            active_tail = find_active_tail(current, linkage_type=linkage_type)
            candidates = []
            n_current = current.GetNumAtoms()
            new_atoms_range = range(n_current, n_current + num_monomer_atoms)

            for angle in angles:
                candidate = attach_at_angle(current, monomer_3d, angle, active_tail, monomer_head_idx,
                                            linkage_type=linkage_type)
                if candidate is not None:
                    if not check_clash(candidate, new_atoms_range, enzyme_coords, config):
                        energy = score_energy(candidate)
                        candidates.append((candidate, energy))

            if not candidates:
                logger.warning(f"Growth failed at step {step}: No clash-free conformations found.")
                return None

            current = min(candidates, key=lambda x: x[1])[0]
        
    # 4. Final sanitization and hydrogen restoration
    # Clean up any remaining radical electrons to prevent valency issues/implicit Hs
    for atom in current.GetAtoms():
        atom.SetNumRadicalElectrons(0)
        
    Chem.SanitizeMol(current)
    current = Chem.AddHs(current, addCoords=True)
    # Relax only the hydrogens to preserve coordinates of the clash-free heavy skeleton
    optimize_hydrogens(current)
    
    # Final hydrogen clash check against enzyme (on grown monomers only)
    if not validate_final_hydrogens(current, enzyme_coords, num_anchor_heavy, threshold=1.2):
        logger.warning("Final hydrogen clash check failed: optimized polymer hydrogens clash with the enzyme.")
        return None
        
    # 5. Compute Gasteiger partial charges for downstream scoring/docking
    try:
        AllChem.ComputeGasteigerCharges(current)
    except Exception:
        pass  # Non-fatal — charges are a bonus for scoring accuracy
    
    return current

def validate_final_hydrogens(mol, enzyme_coords, num_anchor_heavy, threshold=1.2):
    conf = mol.GetConformer()
    h_indices = []
    for i in range(mol.GetNumAtoms()):
        atom = mol.GetAtomWithIdx(i)
        if atom.GetAtomicNum() == 1:
            neighbors = atom.GetNeighbors()
            if neighbors:
                parent_idx = neighbors[0].GetIdx()
                if parent_idx >= num_anchor_heavy:
                    h_indices.append(i)
                    
    if len(enzyme_coords) > 0 and len(h_indices) > 0:
        h_coords = np.array([conf.GetAtomPosition(i) for i in h_indices])
        dists = np.linalg.norm(
            h_coords[:, np.newaxis, :] - enzyme_coords[np.newaxis, :, :], axis=2)
        
        severe = dists[dists < 0.8]
        if len(severe) > 0:
            logger.warning(f"Detected {len(severe)} SEVERE hydrogen clashes < 0.8A with the enzyme (min dist: {np.min(dists):.2f} A). Rejecting pose.")
            return False
            
        minor = dists[(dists >= 0.8) & (dists < threshold)]
        if len(minor) > 0:
            logger.warning(f"Detected {len(minor)} minor hydrogen clashes (min dist: {np.min(dists):.2f} A) with the enzyme. "
                           f"These will be resolved dynamically during OpenMM energy minimization in Phase 4.")
    return True
