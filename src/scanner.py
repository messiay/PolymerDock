from Bio.PDB import PDBParser
import os
import yaml

def scan_catalytic_viability(complex_pdb, enzyme_data, config):
    """
    Checks if the scissile carbonyl carbon of the polymer ligand is within 
    catalytic attack distance of the enzyme nucleophile (e.g. Ser160 OG).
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
    scissile_bond_position = enzyme_data.get('scissile_bond_position', 'terminal') if enzyme_data else 'terminal'
    
    # 3. Detect scissile carbons in the ligand geometrically
    carbons = [atom for atom in ligand_atoms if atom.element == 'C']
    oxygens = [atom for atom in ligand_atoms if atom.element == 'O']
    
    scissile_carbons = []
    
    if scissile_bond_type == 'glycosidic_carbon':
        # Find carbon atoms with >= 2 oxygen neighbors within 1.5 A
        for c_atom in carbons:
            o_neighbors = 0
            for o_atom in oxygens:
                dist = (c_atom.get_vector() - o_atom.get_vector()).norm()
                if dist <= 1.5:
                    o_neighbors += 1
            if o_neighbors >= 2:
                scissile_carbons.append(c_atom)
    else:
        # Default: ester_carbonyl
        for c_atom in carbons:
            is_carbonyl = False
            for o_atom in oxygens:
                dist = (c_atom.get_vector() - o_atom.get_vector()).norm()
                if 1.15 <= dist <= 1.30:
                    is_carbonyl = True
                    break
            if is_carbonyl:
                scissile_carbons.append(c_atom)
                
        # Note: for multi-monomer polymers every repeating-unit carbonyl is
        # a potential scissile bond.  We intentionally do NOT restrict to
        # "terminal" carbons — the min-distance step below picks the one
        # actually closest to the nucleophile (usually the interior one that
        # was docked into the active site).
        # The old terminal-only filter was discarding interior scissile carbons
        # and causing inflated attack distances.
                
    if not scissile_carbons:
        raise ValueError(f"No scissile carbons of type '{scissile_bond_type}' detected in the polymer ligand.")
        
    # 4. Measure minimum attack distance
    min_dist = float('inf')
    best_c_atom = None
    for c_atom in scissile_carbons:
        for P_nuc in P_nucs:
            dist = (c_atom.get_vector() - P_nuc).norm()
            if dist < min_dist:
                min_dist = dist
                best_c_atom = c_atom
            
    # Check mechanism parameters if present
    mechanism = enzyme_data.get('mechanism', 'serine_hydrolase') if enzyme_data else 'serine_hydrolase'
    mech_params = config.get('mechanism_params', {}).get(mechanism, {})
    
    cutoff = mech_params.get('cutoff_distance',
             enzyme_data.get('catalytic_cutoff_override',
             config['filters'].get('catalytic_cutoff', 4.5))) if enzyme_data else config['filters'].get('catalytic_cutoff', 4.5)
        
    verdict = 'PASS' if min_dist < cutoff else 'FAIL'
    
    return verdict, min_dist
