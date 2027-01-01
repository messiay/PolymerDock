import logging
import os
from rdkit import Chem

def setup_logging(output_dir='./results'):
    os.makedirs(output_dir, exist_ok=True)
    logger = logging.getLogger('simdock')
    logger.setLevel(logging.INFO)
    if not logger.handlers:
        file_handler = logging.FileHandler(os.path.join(output_dir, 'run.log'))
        file_handler.setFormatter(logging.Formatter('%(asctime)s [%(levelname)s] %(message)s'))
        stream_handler = logging.StreamHandler()
        stream_handler.setFormatter(logging.Formatter('%(asctime)s [%(levelname)s] %(message)s'))
        logger.addHandler(file_handler)
        logger.addHandler(stream_handler)
    return logger

def save_complex(enzyme_pdb, ligand_mol, output_pdb):
    """
    Combines the enzyme PDB file and the RDKit ligand molecule into a single 
    complex PDB file, shifting serial numbers and CONECT records to prevent
    overlapping index collision issues.
    """
    if not os.path.exists(enzyme_pdb):
        raise FileNotFoundError(f"Enzyme PDB file not found at {enzyme_pdb}")
        
    with open(enzyme_pdb, 'r') as f:
        enzyme_lines = f.readlines()
        
    # Remove lines with END or CONECT to prevent PDB structure errors
    clean_enzyme_lines = []
    num_protein_atoms = 0
    for line in enzyme_lines:
        if line.startswith("END") or line.startswith("CONECT"):
            continue
        clean_enzyme_lines.append(line)
        if line.startswith("ATOM") or line.startswith("HETATM"):
            num_protein_atoms += 1
        
    # Assign unique PDB atom names to prevent Bio.PDB from collapsing atoms with identical names
    ligand_copy = Chem.Mol(ligand_mol)
    for idx, atom in enumerate(ligand_copy.GetAtoms()):
        symbol = atom.GetSymbol()
        name = f"{symbol}{idx+1}"
        if len(symbol) == 1 and len(name) < 4:
            name = " " + name
        name = f"{name:<4}"[:4]
        mi = Chem.AtomPDBResidueInfo()
        mi.SetName(name)
        mi.SetResidueName("UNL")
        mi.SetResidueNumber(1)
        mi.SetIsHeteroAtom(True)
        atom.SetMonomerInfo(mi)

    ligand_pdb_block = Chem.MolToPDBBlock(ligand_copy)
    
    # Shift ligand atom indices and CONECT records to match the merged numbering
    shifted_ligand_lines = []
    for line in ligand_pdb_block.splitlines():
        if line.startswith("ATOM") or line.startswith("HETATM"):
            serial = int(line[6:11])
            new_serial = serial + num_protein_atoms
            new_line = line[:6] + f"{new_serial:>5}" + line[11:]
            shifted_ligand_lines.append(new_line)
        elif line.startswith("CONECT"):
            parts = [line[:6]]
            for i in range(6, len(line.rstrip()), 5):
                field = line[i:i+5]
                if field.strip():
                    val = int(field)
                    parts.append(f"{val + num_protein_atoms:>5}")
            shifted_ligand_lines.append("".join(parts))
        else:
            shifted_ligand_lines.append(line)
            
    shifted_pdb_block = "\n".join(shifted_ligand_lines) + "\n"
    
    # Write merged files
    with open(output_pdb, 'w') as f:
        f.writelines(clean_enzyme_lines)
        last_non_empty = next((ln for ln in reversed(clean_enzyme_lines) if ln.strip()), "")
        if not last_non_empty.startswith("TER"):
            f.write("TER\n")
        f.write(shifted_pdb_block)
        f.write("END\n")
        
    return output_pdb
