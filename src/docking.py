import subprocess
import os
import shutil
import yaml
from rdkit import Chem
from meeko import MoleculePreparation
try:
    from meeko import PDBQTWriterLegacy
except ImportError:
    PDBQTWriterLegacy = None
import logging

logger = logging.getLogger('simdock')

def prepare_ligand_pdbqt(rdkit_mol, output_path):
    """
    Converts an RDKit molecule to a PDBQT file using Meeko.
    Ensures that the input molecule has explicit hydrogens with coordinates as required by Meeko.
    """
    mol_with_hs = Chem.AddHs(rdkit_mol, addCoords=True)
    preparator = MoleculePreparation()
    mol_setups = preparator.prepare(mol_with_hs)
    if PDBQTWriterLegacy is not None and mol_setups:
        pdbqt_str, is_ok, err_msg = PDBQTWriterLegacy.write_string(mol_setups[0])
        if not is_ok:
            raise RuntimeError(f"Meeko PDBQT writing failed: {err_msg}")
    else:
        pdbqt_str = preparator.write_pdbqt_string()
    
    with open(output_path, 'w') as f:
        f.write(pdbqt_str)
    return output_path


def run_docking_cmd(cmd):
    """
    Runs a subprocess command and handles errors.
    """
    logger.info(f"Executing: {' '.join(cmd)}")
    result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"Docking execution failed: {result.stderr}")
    return result.stdout

def prepare_receptor_pdbqt(pdb_file, out_dir):
    """
    Converts a PDB receptor file to a valid PDBQT file suitable for AutoDock Vina.
    Strategy (in order of preference):
      1. OpenBabel (obabel) — most widely available, adds Gasteiger charges.
      2. meeko mk_prepare_receptor.py — accurate, requires meeko >= 0.4.
      3. Raises RuntimeError with clear instructions rather than silently copying.
    """
    receptor_pdbqt = os.path.join(out_dir, "receptor.pdbqt")

    # 1. Try OpenBabel
    if shutil.which('obabel') is not None:
        try:
            result = subprocess.run(
                ['obabel', '-ipdb', pdb_file, '-opdbqt', '-O', receptor_pdbqt,
                 '--partialcharge', 'gasteiger', '-xr'],
                stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
            )
            if result.returncode == 0 and os.path.exists(receptor_pdbqt):
                # Strip non-coordinate header/title tags that can cause Vina PDBQT parse errors on raw PDBs
                with open(receptor_pdbqt, 'r', encoding='utf-8') as rf:
                    pdbqt_lines = [
                        ln for ln in rf
                        if ln.startswith(('ATOM', 'HETATM', 'TER', 'END', 'REMARK', 'ROOT', 'ENDROOT', 'BRANCH', 'ENDBRANCH', 'TORSDOF'))
                    ]
                with open(receptor_pdbqt, 'w', encoding='utf-8') as wf:
                    wf.writelines(pdbqt_lines)
                logger.info(f"Receptor PDBQT prepared via obabel: {receptor_pdbqt}")
                return receptor_pdbqt
            else:
                logger.warning(f"obabel conversion failed: {result.stderr.strip()}")
        except Exception as e:
            logger.warning(f"obabel call raised exception: {e}")

    # 2. Try meeko mk_prepare_receptor
    mk_prepare = shutil.which('mk_prepare_receptor.py') or shutil.which('mk_prepare_receptor')
    if mk_prepare is None:
        import sys
        py_dir = os.path.dirname(sys.executable)
        potential_paths = [
            os.path.join(py_dir, 'Scripts', 'mk_prepare_receptor.exe'),
            os.path.join(py_dir, 'Scripts', 'mk_prepare_receptor.py'),
            os.path.join(py_dir, 'bin', 'mk_prepare_receptor'),
            os.path.join(py_dir, 'mk_prepare_receptor'),
            os.path.join(py_dir, '..', 'Scripts', 'mk_prepare_receptor.exe'), # fallback if python is in AppData/Local/Python/bin
            os.path.join(py_dir, '..', 'Scripts', 'mk_prepare_receptor.py'),
        ]
        for p in potential_paths:
            if os.path.exists(p):
                mk_prepare = p
                break

    if mk_prepare is not None:
        try:
            # meeko v0.5+ requires -p/--write_pdbqt flag and writes to output_basename.pdbqt
            output_basename = os.path.splitext(receptor_pdbqt)[0]
            result = subprocess.run(
                [mk_prepare, '-i', pdb_file, '-o', output_basename, '-p'],
                stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
            )
            if os.path.exists(receptor_pdbqt):
                logger.info(f"Receptor PDBQT prepared via meeko: {receptor_pdbqt}")
                return receptor_pdbqt
            else:
                logger.warning(f"mk_prepare_receptor failed: {result.stderr.strip()}")
        except Exception as e:
            logger.warning(f"mk_prepare_receptor call raised exception: {e}")


    # 3. Fail loudly — a plain .pdb copy is NOT a valid PDBQT
    raise RuntimeError(
        f"Cannot prepare receptor PDBQT for Vina from '{pdb_file}'.\n"
        "Please install either:\n"
        "  • OpenBabel: conda install -c conda-forge openbabel\n"
        "  • meeko >= 0.4: pip install meeko\n"
        "Alternatively, switch config 'docking.engine' to 'gnina' which accepts PDB directly."
    )


def dock_anchor(anchor_mol, enzyme_pdb, center, config):
    """
    Docks the anchor fragment into the enzyme active site using GNINA or Vina.
    Implements automatic box size retries.
    """
    engine = config['docking'].get('engine', 'gnina').lower()
    out_dir = config['paths'].get('output_dir', './results')
    os.makedirs(out_dir, exist_ok=True)
    
    # Paths for files
    anchor_pdb = os.path.join(out_dir, "anchor.pdb")
    Chem.MolToPDBFile(anchor_mol, anchor_pdb)
    
    anchor_pdbqt = os.path.join(out_dir, "anchor.pdbqt")
    prepare_ligand_pdbqt(anchor_mol, anchor_pdbqt)
    
    # Prepare the receptor for docking.
    # For GNINA, the raw PDB is accepted directly.
    # For Vina, a valid PDBQT with Gasteiger charges is mandatory.
    receptor_file = enzyme_pdb
    if engine == 'vina':
        if receptor_file.endswith('.pdb'):
            receptor_file = prepare_receptor_pdbqt(receptor_file, out_dir)
            
    num_modes = config['docking'].get('num_modes', 9)
    
    # Automatically select exhaustiveness based on Colab vs. local environment
    is_colab = os.path.exists('/content') or 'COLAB_GPU' in os.environ
    if is_colab:
        exhaustiveness = config['docking'].get('vina_exhaustiveness_colab', 4)
    else:
        exhaustiveness = config['docking'].get('vina_exhaustiveness', 8)
    
    # Docking box settings
    padding = config['docking'].get('box_padding', 10.0)
    retry_padding = config['docking'].get('box_padding_retry', 5.0)
    
    # Base box size (approximate ligand size + padding)
    # Let's compute box size from ligand coordinates or use a default 15x15x15 box.
    box_size = 15.0 + padding
    
    out_poses = os.path.join(out_dir, "docked_poses.sdf" if engine == 'gnina' else "docked_poses.pdbqt")
    
    # Command builder
    def build_command(current_box_size):
        seed = config['docking'].get('random_seed', 42)
        if engine == 'gnina':
            gnina_bin = config['paths'].get('gnina_binary', 'gnina')
            if not os.path.exists(gnina_bin) and shutil.which('gnina') is not None:
                gnina_bin = 'gnina'
            cmd = [
                gnina_bin,
                '-r', receptor_file,
                '-l', anchor_pdb, # GNINA accepts PDB or SDF for ligand
                '--center_x', str(center[0]),
                '--center_y', str(center[1]),
                '--center_z', str(center[2]),
                '--size_x', str(current_box_size),
                '--size_y', str(current_box_size),
                '--size_z', str(current_box_size),
                '--exhaustiveness', str(exhaustiveness),
                '--num_modes', str(num_modes),
                '--seed', str(seed),
                '--out', out_poses
            ]
        else: # Vina fallback
            vina_bin = config['paths'].get('vina_binary', 'vina')
            if not os.path.exists(vina_bin) and shutil.which('vina') is not None:
                vina_bin = 'vina'
            cmd = [
                vina_bin,
                '--receptor', receptor_file,
                '--ligand', anchor_pdbqt,
                '--center_x', str(center[0]),
                '--center_y', str(center[1]),
                '--center_z', str(center[2]),
                '--size_x', str(current_box_size),
                '--size_y', str(current_box_size),
                '--size_z', str(current_box_size),
                '--exhaustiveness', str(exhaustiveness),
                '--num_modes', str(num_modes),
                '--seed', str(seed),
                '--out', out_poses
            ]
        return cmd
        
    # Run with retry
    try:
        run_docking_cmd(build_command(box_size))
    except Exception as e:
        logger.warning(f"Docking failed with box size {box_size}. Retrying with larger box...")
        # Retry with larger box
        box_size += retry_padding
        try:
            run_docking_cmd(build_command(box_size))
        except Exception as retry_err:
            raise RuntimeError(f"Docking failed on retry: {retry_err}")
            
    # Parse docked poses from out_poses back into RDKit molecules
    poses = []
    if os.path.exists(out_poses):
        if out_poses.endswith('.sdf'):
            supplier = Chem.SDMolSupplier(out_poses, sanitize=False)
            for mol in supplier:
                if mol is not None:
                    try:
                        Chem.SanitizeMol(mol)
                        poses.append(mol)
                    except Exception as e:
                        logger.warning(f"Discarding docked pose due to sanitization failure: {e}")
                        continue
        else:
            with open(out_poses, 'r') as f:
                lines = f.readlines()
                
            current_pose_lines = []
            for line in lines:
                if line.startswith("MODEL"):
                    current_pose_lines = []
                elif line.startswith("ENDMDL"):
                    # Clean PDBQT specific columns to prevent RDKit crashes
                    cleaned_lines = []
                    for p in current_pose_lines:
                        if p.startswith("ATOM") or p.startswith("HETATM"):
                            # Replace the AutoDock atom type at columns 77-78 with standard element
                            element = p[77:79].strip()
                            # simple hack: just remove it, MolFromPDBBlock tries to infer from atom name
                            cleaned_lines.append(p[:76] + "    \n")
                        else:
                            cleaned_lines.append(p)
                            
                    pose_str = "".join(cleaned_lines)
                    pose_mol = Chem.MolFromPDBBlock(pose_str, sanitize=False)
                    if pose_mol:
                        poses.append(pose_mol)
                else:
                    current_pose_lines.append(line)
                    
            if not poses:
                pose_mol = Chem.MolFromPDBFile(out_poses, sanitize=False)
                if pose_mol:
                    poses.append(pose_mol)
                
    # Assign bond orders from the template (anchor_mol) and sanitize
    from rdkit.Chem import AllChem
    template_mol = Chem.MolFromPDBFile(anchor_pdb, removeHs=False)
    if template_mol is not None:
        template_heavy = Chem.RemoveHs(template_mol)
    else:
        template_heavy = Chem.RemoveHs(anchor_mol)
    
    assigned_poses = []
    for idx, pose in enumerate(poses):
        try:
            pose_heavy = Chem.RemoveHs(pose)
            assigned_pose = AllChem.AssignBondOrdersFromTemplate(template_heavy, pose_heavy)
            Chem.SanitizeMol(assigned_pose)
            assigned_poses.append(assigned_pose)
        except Exception as e:
            logger.warning(f"Failed to assign bond orders/sanitize pose {idx+1}: {e}")
            
    return assigned_poses
def slice_polymer_fragment(polymer_mol, start_monomer, num_monomers, atoms_per_monomer):
    """
    Slices a continuous fragment out of a larger RDKit polymer molecule.
    Handles explicit hydrogens correctly by keeping both the heavy atoms of the
    sliced monomers and their bonded hydrogens.
    """
    from rdkit.Chem import RWMol, SanitizeMol, SanitizeFlags

    # Identify all heavy atoms in the molecule
    heavy_atoms = [atom.GetIdx() for atom in polymer_mol.GetAtoms() if atom.GetAtomicNum() > 1]
    num_heavy = len(heavy_atoms)
    
    # Infer chain length from number of atoms and atoms_per_monomer
    chain_length = int(round(polymer_mol.GetNumAtoms() / atoms_per_monomer))
    heavy_per_monomer = num_heavy // chain_length

    start_heavy = start_monomer * heavy_per_monomer
    end_heavy = (start_monomer + num_monomers) * heavy_per_monomer

    # Atoms to keep: heavy atoms in the range, plus any hydrogens bonded to them
    keep_indices = set(range(start_heavy, end_heavy))
    for idx in range(start_heavy, end_heavy):
        atom = polymer_mol.GetAtomWithIdx(idx)
        for nbr in atom.GetNeighbors():
            if nbr.GetAtomicNum() == 1:
                keep_indices.add(nbr.GetIdx())

    rw = RWMol(polymer_mol)
    to_remove = [i for i in range(polymer_mol.GetNumAtoms()) if i not in keep_indices]
    for idx in sorted(to_remove, reverse=True):
        rw.RemoveAtom(idx)

    # Clear stale aromatic flags on all remaining atoms and bonds
    for atom in rw.GetAtoms():
        atom.SetIsAromatic(False)
    for bond in rw.GetBonds():
        bond.SetIsAromatic(False)
        from rdkit.Chem import BondType
        if bond.GetBondType() == BondType.AROMATIC:
            bond.SetBondType(BondType.SINGLE)

    try:
        SanitizeMol(
            rw,
            SanitizeFlags.SANITIZE_FINDRADICALS |
            SanitizeFlags.SANITIZE_SETAROMATICITY |
            SanitizeFlags.SANITIZE_SETCONJUGATION |
            SanitizeFlags.SANITIZE_SETHYBRIDIZATION
        )
    except Exception:
        pass

    return rw.GetMol()




def dock_all_interior_positions(full_polymer, enzyme_pdb, center, config, chain_length=None, atoms_per_monomer=None):
    """
    Docks the anchor fragment at all possible interior and terminal positions along the polymer chain.
    """
    anchor_length = config['docking'].get('anchor_length', 3)
    if chain_length is None:
        chain_length = config['docking'].get('chain_length', 6)
    if atoms_per_monomer is None:
        atoms_per_monomer = full_polymer.GetNumAtoms() // chain_length
        
    all_poses = []
    # Slide the anchor window across the polymer chain
    for start in range(0, chain_length - anchor_length + 1):
        try:
            logger.info(f"Docking anchor fragment starting at monomer {start} (window size {anchor_length})...")
            anchor = slice_polymer_fragment(full_polymer, start, anchor_length, atoms_per_monomer)
            poses = dock_anchor(anchor, enzyme_pdb, center, config)
            for pose in poses:
                all_poses.append({
                    'mol': pose,
                    'chain_start': start,
                    'is_interior': start > 0
                })
        except Exception as e:
            logger.warning(f"Docking failed at start position {start}: {e}")
    return all_poses
