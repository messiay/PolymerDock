"""
src/optimizer.py
----------------
Implements a rigid-body local grid search optimizer for polymer ligand poses.
Translates the ligand on a 3D grid around its current position to find the
offset that minimizes steric clashes (MM-GBSA score) and preserves catalytic proximity.
"""

import os
import tempfile
import logging
import numpy as np
from rdkit import Chem
from src.scanner import scan_catalytic_viability
from src.scorer import score_binding
from src.utils import save_complex

logger = logging.getLogger('simdock')

def local_grid_optimize(ligand_mol, enzyme_pdb, enzyme_data, config, grid_range=0.2, step=0.1):
    """
    Translates the ligand coordinates over a small local 3D grid to find
    the translation offset that resolves steric clashes with the enzyme.
    
    Arguments:
        ligand_mol: RDKit molecule of the grown polymer
        enzyme_pdb: Path to the enzyme PDB file
        enzyme_data: Dict of enzyme parameters (catalytic residues, cutoff, etc.)
        config: Simulation configuration dict
        grid_range: Max translation distance in Angstroms (e.g. 0.2)
        step: Grid resolution in Angstroms (e.g. 0.1)
        
    Returns:
        The optimized RDKit molecule with translated coordinates.
    """
    conf = ligand_mol.GetConformer()
    orig_coords = np.array([conf.GetAtomPosition(i) for i in range(ligand_mol.GetNumAtoms())])
    
    # Generate grid offsets (e.g., [-0.2, -0.1, 0.0, 0.1, 0.2])
    offsets = np.arange(-grid_range, grid_range + step / 2.0, step)
    
    best_score = float('inf')
    best_offset = (0.0, 0.0, 0.0)
    best_mol = ligand_mol
    best_dist = float('inf')
    
    # Obtain cutoff distance
    cutoff = enzyme_data.get('catalytic_cutoff_override',
                             config['filters'].get('catalytic_cutoff', 4.5))
    
    with tempfile.NamedTemporaryFile(suffix='.pdb', delete=False) as f:
        tmp_pdb = f.name
        
    try:
        # 1. Evaluate original position first
        save_complex(enzyme_pdb, ligand_mol, tmp_pdb)
        try:
            _, initial_dist = scan_catalytic_viability(tmp_pdb, enzyme_data, config)
            initial_score_data = score_binding(tmp_pdb, ligand_resname='UNL', config=config)
            best_score = initial_score_data['final_score']
            best_dist = initial_dist
        except Exception:
            pass
            
        # 2. Grid search loop
        for dx in offsets:
            for dy in offsets:
                for dz in offsets:
                    # Skip original pose (already evaluated)
                    if abs(dx) < 1e-5 and abs(dy) < 1e-5 and abs(dz) < 1e-5:
                        continue
                        
                    translated_mol = Chem.Mol(ligand_mol)
                    t_conf = translated_mol.GetConformer()
                    for i in range(translated_mol.GetNumAtoms()):
                        pos = orig_coords[i] + np.array([dx, dy, dz])
                        t_conf.SetAtomPosition(i, pos)
                        
                    save_complex(enzyme_pdb, translated_mol, tmp_pdb)
                    try:
                        # Ensure the scissile carbonyl stays within catalytic distance
                        verdict, dist = scan_catalytic_viability(tmp_pdb, enzyme_data, config)
                        if dist > (cutoff + 1.5): # allow a small buffer for grid shift
                            continue
                            
                        score_data = score_binding(tmp_pdb, ligand_resname='UNL', config=config)
                        score = score_data['final_score']
                        
                        if score < best_score:
                            best_score = score
                            best_offset = (dx, dy, dz)
                            best_mol = translated_mol
                            best_dist = dist
                    except Exception:
                        continue
    finally:
        if os.path.exists(tmp_pdb):
            try:
                os.unlink(tmp_pdb)
            except OSError:
                pass
                
    if best_offset != (0.0, 0.0, 0.0):
        logger.info(f"    Grid Optimizer: Shift ({best_offset[0]:.2f}, {best_offset[1]:.2f}, {best_offset[2]:.2f}) improved score to {best_score:.2f} kcal/mol (dist={best_dist:.2f}A)")
    else:
        logger.info("    Grid Optimizer: No better offset found, keeping original pose.")
        
    return best_mol
