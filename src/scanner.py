from Bio.PDB import PDBParser
import numpy as np
import os
import yaml

def _compute_angle_deg(p1, p2, p3):
    """Computes the angle p1-p2-p3 in degrees."""
    v1 = p1 - p2
    v2 = p3 - p2
    n1 = np.linalg.norm(v1)
    n2 = np.linalg.norm(v2)
    if n1 < 1e-8 or n2 < 1e-8:
        return None
    cos_theta = np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0)
    return float(np.degrees(np.arccos(cos_theta)))

def scan_catalytic_viability(complex_pdb, enzyme_data, config, return_details=False):
    """
    Checks if the scissile atom of the polymer ligand is within catalytic attack
    distance of the enzyme nucleophile (e.g. Ser160 OG), and computes the
    nucleophilic attack angle (Burgi-Dunitz angle for carbonyls).
    """
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('complex', complex_pdb)
    model = structure[0]
    
    # Get nucleophile parameters
    nuc_res_num = enzyme_data.get("nucleophile_res_num", 160)
    nuc_atom_name = enzyme_data.get("nucleophile_atom_name", "OG")
    
    # 1. Locate the nucleophile residue
    res_obj = None
    for chain in model:
        if nuc_res_num in chain:
            res_obj = chain[nuc_res_num]
            break
    if res_obj is None:
        for residue in model.get_residues():
            if residue.id[1] == nuc_res_num:
                res_obj = residue
                break
                
    if res_obj is None:
        raise ValueError(f"Nucleophile residue {nuc_res_num} not found in structure.")
        
    # Determine the nucleophilic atoms based on residue name
    nuc_atoms = []
    res_name = res_obj.get_resname()
    if res_name == 'ASP':
        for atom_name in ['OD1', 'OD2']:
            if atom_name in res_obj:
                nuc_atoms.append(res_obj[atom_name])
    elif res_name == 'GLU':
        for atom_name in ['OE1', 'OE2']:
            if atom_name in res_obj:
                nuc_atoms.append(res_obj[atom_name])
    else:
        if nuc_atom_name in res_obj:
            nuc_atoms.append(res_obj[nuc_atom_name])
            
    if not nuc_atoms:
        for atom in res_obj.get_atoms():
            if atom.get_name() == nuc_atom_name:
                nuc_atoms.append(atom)
                break
                
    if not nuc_atoms:
        raise ValueError(f"No nucleophile atoms found in residue {nuc_res_num} ({res_name})")
        
    P_nucs = [atom.get_vector() for atom in nuc_atoms]
    
    # 2. Extract ligand atoms (residues with non-blank hetero flags or names like UNL/LIG/POL)
    ligand_atoms = []
    for residue in model.get_residues():
        res_name = residue.get_resname()
        res_id = residue.get_id()
        # RDKit writes PDB blocks with residue name UNL by default.
        if res_id[0].startswith('H_') or res_name in ['UNL', 'LIG', 'UNK', 'POL']:
            for atom in residue.get_atoms():
                ligand_atoms.append(atom)
                
    if not ligand_atoms:
        raise ValueError("No ligand atoms (residue UNL/LIG/UNK/POL or HETATM) found in complex.")
        
    scissile_bond_type = enzyme_data.get('scissile_bond_type', 'ester_carbonyl') if enzyme_data else 'ester_carbonyl'
    
    # 3. Detect scissile carbons in the ligand geometrically (with bond-class specificity)
    carbons = [atom for atom in ligand_atoms if atom.element == 'C']
    oxygens = [atom for atom in ligand_atoms if atom.element == 'O']
    nitrogens = [atom for atom in ligand_atoms if atom.element == 'N']

    scissile_candidates = []       # matching-class scissile carbons
    fallback_candidates = []       # any carbonyl carbon (used for negative controls)
    bond_class_match = False

    if scissile_bond_type == 'glycosidic_carbon':
        # Acetal carbon: C bonded to >= 2 oxygen atoms within 1.5 A
        for c_atom in carbons:
            bonded_os = [
                o_atom for o_atom in oxygens
                if (c_atom.get_vector() - o_atom.get_vector()).norm() <= 1.5
            ]
            if len(bonded_os) >= 2:
                scissile_candidates.append((c_atom, bonded_os))
        bond_class_match = len(scissile_candidates) > 0
    else:
        # Classify every carbonyl C=O carbon as true ester, carboxylic acid, or amide
        ester_candidates = []
        acid_candidates = []
        amide_candidates = []

        for c_atom in carbons:
            c_vec = c_atom.get_vector()
            carbonyl_os = [
                o_atom for o_atom in oxygens
                if 1.15 <= (c_vec - o_atom.get_vector()).norm() <= 1.30
            ]
            if not carbonyl_os:
                continue
            fallback_candidates.append((c_atom, carbonyl_os))

            # Check for bonded nitrogen (amide C(=O)-N)
            has_n_neighbor = any(
                (c_vec - n_atom.get_vector()).norm() <= 1.55
                for n_atom in nitrogens
            )
            if has_n_neighbor:
                amide_candidates.append((c_atom, carbonyl_os))
                continue

            # Check for single-bonded ester/acid oxygen (1.30 < d <= 1.50 A)
            single_os = [
                o_atom for o_atom in oxygens
                if 1.30 < (c_vec - o_atom.get_vector()).norm() <= 1.50
            ]
            is_true_ester = False
            for o_atom in single_os:
                o_vec = o_atom.get_vector()
                other_c_count = sum(
                    1 for c2 in carbons
                    if c2 is not c_atom and (o_vec - c2.get_vector()).norm() <= 1.60
                )
                if other_c_count >= 1:
                    is_true_ester = True
                    break

            if is_true_ester:
                ester_candidates.append((c_atom, carbonyl_os))
            elif single_os:
                acid_candidates.append((c_atom, carbonyl_os))

        if scissile_bond_type == 'amide_carbonyl':
            if amide_candidates:
                scissile_candidates = amide_candidates
                bond_class_match = True
            else:
                scissile_candidates = fallback_candidates
                bond_class_match = False
        else:
            # ester_carbonyl: require true interior ester C(=O)-O-C (never confuse amide C(=O)-N)
            if ester_candidates:
                scissile_candidates = ester_candidates
                bond_class_match = True
            else:
                scissile_candidates = fallback_candidates
                bond_class_match = False

    if not scissile_candidates:
        raise ValueError(f"No scissile carbons of type '{scissile_bond_type}' detected in the polymer ligand.")
        
    # 4. Measure minimum attack distance and corresponding nucleophile/scissile atoms
    min_dist = float('inf')
    best_c_atom = None
    best_o_atoms = []
    best_p_nuc = None
    for c_atom, bonded_os in scissile_candidates:
        for P_nuc in P_nucs:
            dist = (c_atom.get_vector() - P_nuc).norm()
            if dist < min_dist:
                min_dist = dist
                best_c_atom = c_atom
                best_o_atoms = bonded_os
                best_p_nuc = P_nuc
            
    # Check mechanism parameters if present
    mechanism = enzyme_data.get('mechanism', 'serine_hydrolase') if enzyme_data else 'serine_hydrolase'
    mech_params = config.get('mechanism_params', {}).get(mechanism, {})
    
    cutoff = mech_params.get('cutoff_distance',
             enzyme_data.get('catalytic_cutoff_override',
             config['filters'].get('catalytic_cutoff', 4.5))) if enzyme_data else config['filters'].get('catalytic_cutoff', 4.5)
    angle_min = mech_params.get('attack_angle_min', 90.0)
    angle_max = mech_params.get('attack_angle_max', 120.0)

    # 5. Compute Burgi-Dunitz / nucleophilic attack angle (Nuc -- C -- O)
    attack_angle = None
    if best_c_atom is not None and best_o_atoms and best_p_nuc is not None:
        p_nuc_arr = best_p_nuc.get_array()
        p_c_arr = best_c_atom.get_vector().get_array()
        target_mid = 0.5 * (angle_min + angle_max)
        angles = [
            _compute_angle_deg(p_nuc_arr, p_c_arr, o_atom.get_vector().get_array())
            for o_atom in best_o_atoms
        ]
        valid_angles = [a for a in angles if a is not None]
        if valid_angles:
            attack_angle = min(valid_angles, key=lambda a: abs(a - target_mid))

    angle_pass = (attack_angle is not None) and (angle_min <= attack_angle <= angle_max)
    verdict = 'PASS' if min_dist < cutoff else 'FAIL'
    catalytic_verdict = 'NON_SUBSTRATE' if not bond_class_match else verdict
    
    if return_details:
        return {
            'verdict': verdict,
            'catalytic_verdict': catalytic_verdict,
            'bond_class_match': bool(bond_class_match),
            'distance': float(min_dist),
            'cutoff': float(cutoff),
            'attack_angle': float(attack_angle) if attack_angle is not None else None,
            'angle_min': float(angle_min),
            'angle_max': float(angle_max),
            'angle_pass': bool(angle_pass),
        }
    return verdict, float(min_dist)
