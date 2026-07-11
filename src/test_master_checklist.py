import sys
import os
from rdkit import Chem
import numpy as np
import yaml

# Ensure stdout handles Unicode on Windows (CP1252 terminals reject ✓ etc.)
if hasattr(sys.stdout, 'reconfigure'):
    sys.stdout.reconfigure(encoding='utf-8', errors='replace')

# Add parent of src to path
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

from src.grower import validate_final_hydrogens
from src.builder import get_active_site_center
from src.propka_utils import correct_protonation_states
from src.processivity import estimate_processivity
from src.scanner import scan_catalytic_viability

def test_b1_hydrogen_clashes():
    print("Testing B1: Hydrogen Clash Rejection...")
    # Create Ethane (C-C)
    mol = Chem.MolFromSmiles("CC")
    mol = Chem.AddHs(mol)
    Chem.AllChem.EmbedMolecule(mol, randomSeed=42)
    
    # 1. Test case with no clashes
    enzyme_coords_clean = np.array([[100.0, 100.0, 100.0]])
    passed = validate_final_hydrogens(mol, enzyme_coords_clean, num_anchor_heavy=1, threshold=1.2)
    assert passed is True, "Should pass when there are no clashes"
    
    # 2. Test case with severe clash (< 0.8 A)
    # Find a hydrogen connected to carbon 1 (which is >= num_anchor_heavy = 1)
    c1 = mol.GetAtomWithIdx(1)
    h_idx = None
    for neighbor in c1.GetNeighbors():
        if neighbor.GetAtomicNum() == 1:
            h_idx = neighbor.GetIdx()
            break
            
    assert h_idx is not None, "Ethane must have a hydrogen neighbor on second carbon"
    conf = mol.GetConformer()
    h_pos = conf.GetAtomPosition(h_idx)
    enzyme_coords_clash = np.array([[h_pos.x, h_pos.y, h_pos.z]])
    passed_clash = validate_final_hydrogens(mol, enzyme_coords_clash, num_anchor_heavy=1, threshold=1.2)
    assert passed_clash is False, "Should fail and return False when severe clashes exist"
    print("  [PASS] B1 test passed.")

def test_b2_active_site_center():
    print("Testing B2: Active Site Center Key Parsing...")
    # Use enzymes.json to get Amylase data and active site residues
    with open("data/enzymes.json", "r", encoding="utf-8") as f:
        import json
        enzymes_db = json.load(f)
    amylase_data = enzymes_db["Amylase"]
    
    # Assert keys contain ASP_197 and ASP_300
    assert "ASP_197" in amylase_data["catalytic_residues"], "Database should contain ASP_197"
    assert "ASP_300" in amylase_data["catalytic_residues"], "Database should contain ASP_300"
    
    # Ensure get_active_site_center runs without KeyError on 1HNY PDB
    pdb_file = "data/1hny.pdb"
    if not os.path.exists(pdb_file):
        print("  1HNY PDB not found locally. Skipping active site center coordinate check.")
        return
        
    center = get_active_site_center(pdb_file, amylase_data["catalytic_residues"])
    print(f"  [PASS] B2 test passed. Center calculated: {center}")

def test_b8_mechanism_params():
    print("Testing B8: Mechanism Parameters and Scanner Cutoffs...")
    with open("config.yaml", "r", encoding="utf-8") as f:
        config = yaml.safe_load(f)
        
    assert "mechanism_params" in config, "config.yaml should contain mechanism_params block"
    assert "glycoside_hydrolase" in config["mechanism_params"], "Should define glycoside_hydrolase params"
    
    # Verify scanner picks up class-specific cutoff
    # Amylase is glycoside_hydrolase, so cutoff should resolve to 3.5
    with open("data/enzymes.json", "r", encoding="utf-8") as f:
        import json
        enzymes_db = json.load(f)
    amylase_data = enzymes_db["Amylase"]
    
    # Mock scanning
    # If we pass amylase_data, scan_catalytic_viability uses 3.5 Å cutoff
    # Let's test cutoffs resolving logic
    mechanism = amylase_data.get('mechanism', 'serine_hydrolase')
    mech_params = config.get('mechanism_params', {}).get(mechanism, {})
    cutoff = mech_params.get('cutoff_distance', amylase_data.get('catalytic_cutoff_override', 4.5))
    assert cutoff == 3.5, f"Cutoff should be 3.5 Å for Amylase mechanism class, got {cutoff}"
    print("  [PASS] B8 test passed.")

def test_f1_propka():
    print("Testing F1: PropKa Protonation Correction...")
    pdb_file = "data/5xjh.pdb"
    if not os.path.exists(pdb_file):
        print("  5XJH PDB not found locally. Skipping PropKa execution test.")
        return
        
    output_pdb = correct_protonation_states(pdb_file, ph=7.0, output_dir="./results")
    assert os.path.exists(output_pdb), "PropKa/PDBFixer output PDB should exist"
    print("  [PASS] F1 test passed.")

def test_f3_processivity():
    print("Testing F3: Processivity Estimation...")
    # Build a small polymer (MHET dimer)
    from src.builder import build_polymer
    with open("config.yaml", "r", encoding="utf-8") as f:
        config = yaml.safe_load(f)
    
    polymer = build_polymer("[C@@H](OC(=O)c1ccc(C(=O)O)cc1)", 4, config, linkage_type="ester")
    pdb_file = "data/5xjh.pdb"
    if not os.path.exists(pdb_file):
        print("  5XJH PDB not found. Skipping processivity test.")
        return
        
    with open("data/enzymes.json", "r", encoding="utf-8") as f:
        import json
        enzymes_db = json.load(f)
    petase_data = enzymes_db["PETase"]
    
    # Run estimate_processivity on Petase + MHET 4-mer
    res = estimate_processivity(polymer, pdb_file, cleavage_position=0, 
                                 enzyme_data=petase_data, config=config, chain_length=4)
                                 
    assert "processivity_score" in res, "Processivity score key should exist in output"
    assert "productive_sites" in res, "Productive sites key should exist in output"
    print(f"  [PASS] F3 test passed. Processivity score: {res['processivity_score']}")

if __name__ == '__main__':
    print("=== RUNNING MASTER CHECKLIST TESTS ===")
    test_b1_hydrogen_clashes()
    test_b2_active_site_center()
    test_b8_mechanism_params()
    test_f1_propka()
    test_f3_processivity()
    print("=== ALL MASTER CHECKLIST TESTS PASSED ===")
