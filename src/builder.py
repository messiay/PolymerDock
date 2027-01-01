import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from Bio.PDB import PDBParser
import os

def _find_condensation_sites(monomer, linkage_type='ester'):
    """
    Identifies (head_nuc_idx, acyl_c_idx, leaving_oh_idx) for a closed-shell
    monomer undergoing condensation polymerization (ester or amide).
    Returns None if the monomer lacks the required bifunctional groups.
    """
    acid_pat = Chem.MolFromSmarts('[CX3](=O)[OX2H1]')
    acid_matches = monomer.GetSubstructMatches(acid_pat)
    if not acid_matches:
        return None
    acyl_c_idx = acid_matches[0][0]
    leaving_oh_idx = acid_matches[0][2]
    acid_o_indices = {m[2] for m in acid_matches}

    head_idx = None
    if linkage_type == 'ester':
        oh_pat = Chem.MolFromSmarts('[OX2H1]')
        for m in monomer.GetSubstructMatches(oh_pat):
            o_idx = m[0]
            if o_idx in acid_o_indices:
                continue
            atom = monomer.GetAtomWithIdx(o_idx)
            # Ensure neighbor is not a carbonyl carbon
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
        amine_pat = Chem.MolFromSmarts('[NX3;H2,H1;!$(NC=O)]')
        matches = monomer.GetSubstructMatches(amine_pat)
        if matches:
            head_idx = matches[0][0]

    if head_idx is None:
        return None
    return head_idx, acyl_c_idx, leaving_oh_idx


def build_polymer(smiles_string, chain_length, config=None, linkage_type='ester'):
    """
    Generates a chemically valid 3D polymer molecule from a monomer SMILES string.
    Supports both:
      1. Closed-shell condensation monomers (ester: PET/PLA, amide: Nylon-6)
         with exact H2O leaving-group removal (-OH from -COOH, H from -OH/-NH2).
      2. Legacy radical-terminated monomer SMILES (backward compatibility).
    """
    monomer = Chem.MolFromSmiles(smiles_string)
    if monomer is None:
        raise ValueError(f"Invalid monomer SMILES string: {smiles_string}")

    has_radical = any(a.GetNumRadicalElectrons() > 0 for a in monomer.GetAtoms())

    cond_sites = None
    if not has_radical and linkage_type in ('ester', 'amide'):
        cond_sites = _find_condensation_sites(monomer, linkage_type=linkage_type)

    if cond_sites is not None:
        # Exact condensation polymerization: remove leaving -OH of terminal -COOH
        # and bond acyl C(=O) to incoming nucleophilic -OH or -NH2.
        head_idx, acyl_c_idx, leaving_oh_idx = cond_sites
        rw_mol = Chem.RWMol(monomer)
        active_acyl_c = acyl_c_idx
        active_leaving_oh = leaving_oh_idx

        for i in range(1, chain_length):
            offset = rw_mol.GetNumAtoms()
            rw_mol.InsertMol(monomer)
            new_head = head_idx + offset
            next_acyl_c = acyl_c_idx + offset
            next_leaving_oh = leaving_oh_idx + offset

            rw_mol.AddBond(active_acyl_c, new_head, Chem.BondType.SINGLE)
            rw_mol.RemoveAtom(active_leaving_oh)

            # Removing an atom strictly before `offset` shifts higher indices down by 1
            if active_leaving_oh < next_acyl_c:
                next_acyl_c -= 1
            if active_leaving_oh < next_leaving_oh:
                next_leaving_oh -= 1
            active_acyl_c = next_acyl_c
            active_leaving_oh = next_leaving_oh
    else:
        # Legacy radical / generic linking path (preserves test_phase1.py compatibility)
        LINKAGE_PATTERNS = {
            'ester': ('[CX3](=O)[OX2H1]', 2),
            'amide': ('[CX3](=O)[NX3H1]', 2),
            'glycosidic': ('[OX2H1]', 0),
        }

        tail_idx = None
        if linkage_type in LINKAGE_PATTERNS:
            pattern, match_idx = LINKAGE_PATTERNS[linkage_type]
            pat = Chem.MolFromSmarts(pattern)
            matches = monomer.GetSubstructMatches(pat)
            if matches:
                tail_idx = matches[0][match_idx]

        if tail_idx is None:
            tail_idx = monomer.GetNumAtoms() - 1

        head_idx = None
        for atom in monomer.GetAtoms():
            if atom.GetSymbol() == 'C' and atom.GetNumRadicalElectrons() > 0:
                head_idx = atom.GetIdx()
                break
        if head_idx is None:
            for atom in monomer.GetAtoms():
                if atom.GetSymbol() == 'C' and atom.GetIdx() != tail_idx:
                    head_idx = atom.GetIdx()
                    break
            if head_idx is None:
                head_idx = 0

        rw_mol = Chem.RWMol(monomer)
        num_atoms = monomer.GetNumAtoms()
        active_tail = tail_idx

        for i in range(1, chain_length):
            offset = rw_mol.GetNumAtoms()
            rw_mol.InsertMol(monomer)
            new_head = head_idx + offset
            rw_mol.AddBond(active_tail, new_head, Chem.BondType.SINGLE)
            active_tail = tail_idx + offset

        for i in range(1, chain_length):
            h_idx = head_idx + i * num_atoms
            rw_mol.GetAtomWithIdx(h_idx).SetNumRadicalElectrons(0)

        for i in range(chain_length - 1):
            t_idx = tail_idx + i * num_atoms
            rw_mol.GetAtomWithIdx(t_idx).SetNumRadicalElectrons(0)

    polymer = rw_mol.GetMol()
    Chem.SanitizeMol(polymer)
    polymer = Chem.AddHs(polymer)
    
    # Embed molecule in 3D
    res = AllChem.EmbedMolecule(polymer, randomSeed=42, useExpTorsionAnglePrefs=True, useBasicKnowledge=True)
    if res == -1:
        res = AllChem.EmbedMolecule(polymer, randomSeed=42)
    if res == -1:
        params = AllChem.ETKDGv3()
        params.useRandomCoords = True
        res = AllChem.EmbedMolecule(polymer, params)
        
    if res == -1:
        raise RuntimeError("Failed to generate 3D conformer for polymer.")
        
    # Optimize structure using UFF force field
    AllChem.UFFOptimizeMolecule(polymer)
    
    return polymer

def validate_input_structure(mol):
    """
    Validates that the molecule has 3D coordinates, passes chemical sanitization,
    and has no major self-clashing non-bonded atoms.
    """
    checks = {
        'has_3d_coords': mol.GetNumConformers() > 0,
        'correct_atom_count': mol.GetNumAtoms() > 0,
        'passes_sanitization': True,
        'no_clashing_atoms': True
    }
    
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        checks['passes_sanitization'] = False
        
    if checks['has_3d_coords']:
        conf = mol.GetConformer()
        num_atoms = mol.GetNumAtoms()
        clash_threshold = 0.8  # angstroms
        
        # Build bond connectivity map to avoid checking bonded pairs
        bonded = {}
        for bond in mol.GetBonds():
            i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            bonded[(i, j)] = True
            bonded[(j, i)] = True
            
        for i in range(num_atoms):
            pos_i = conf.GetAtomPosition(i)
            for j in range(i + 1, num_atoms):
                if not bonded.get((i, j), False):
                    dist = (pos_i - conf.GetAtomPosition(j)).Length()
                    if dist < clash_threshold:
                        checks['no_clashing_atoms'] = False
                        break
            if not checks['no_clashing_atoms']:
                break
                
    success = all(checks.values())
    return success, checks

def get_active_site_center(pdb_file, catalytic_residues):
    """
    Detects active site center coordinates dynamically by averaging reactive sidechain
    atoms of specified catalytic residues in the enzyme PDB.
    """
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('enzyme', pdb_file)
    coords = []
    
    model = structure[0]
    # Default to chain A, or pick the first available chain
    if 'A' in model:
        chain = model['A']
    else:
        chain = list(model.get_chains())[0]
        
    sidechain_atoms = {
        'SER': 'OG',
        'HIS': 'NE2',
        'ASP': 'OD1',
        'GLU': 'OE1',
        'CYS': 'SG',
        'LYS': 'NZ',
        'TYR': 'OH'
    }
        
    for res_name, res_num in catalytic_residues.items():
        res_name_clean = res_name.split('_')[0].upper()  # 'ASP_197' -> 'ASP'
        target_atom = sidechain_atoms.get(res_name_clean, 'CA')
        if res_num in chain:
            residue = chain[res_num]
            if target_atom in residue:
                coords.append(residue[target_atom].get_vector().get_array())
            elif 'CA' in residue:
                coords.append(residue['CA'].get_vector().get_array())
            else:
                res_coords = [atom.get_vector().get_array() for atom in residue]
                if res_coords:
                    coords.append(np.mean(res_coords, axis=0))
        else:
            found = False
            for c in model.get_chains():
                if res_num in c:
                    residue = c[res_num]
                    if target_atom in residue:
                        coords.append(residue[target_atom].get_vector().get_array())
                        found = True
                        break
                    elif 'CA' in residue:
                        coords.append(residue['CA'].get_vector().get_array())
                        found = True
                        break
            if not found:
                raise ValueError(f"Residue {res_name} {res_num} not found in the structure.")
                
    if not coords:
        raise ValueError("No coordinates found for catalytic residues.")
    return np.mean(coords, axis=0)
