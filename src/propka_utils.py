import os
import subprocess
import logging

logger = logging.getLogger('simdock')

def correct_protonation_states(pdb_file, ph=7.0, output_dir='./results'):
    """
    Uses PDBFixer to set correct protonation states at pH 7.0.
    Optionally runs PropKa to estimate and log residue pKa values.
    """
    output_pdb = os.path.join(output_dir, 'enzyme_protonated.pdb')
    os.makedirs(output_dir, exist_ok=True)
    
    # 1. Run PropKa to log pKa values of histidines
    try:
        logger.info(f"Running PropKa to calculate residue pKa values at pH {ph}...")
        # Run propka3 CLI as a subprocess
        # We can specify output directory to keep repo root clean
        subprocess.run(['propka3', pdb_file], capture_output=True, text=True, check=True)
        
        # PropKa creates <pdb_file_base>.pka in the current directory
        pka_file = os.path.splitext(os.path.basename(pdb_file))[0] + '.pka'
        if os.path.exists(pka_file):
            with open(pka_file, 'r', encoding='utf-8') as f:
                lines = f.readlines()
            logger.info("PropKa calculated Histidine pKa values:")
            for line in lines:
                if 'HIS' in line and not line.strip().startswith('-'):
                    logger.info(f"  {line.strip()}")
            try:
                os.remove(pka_file)
            except OSError:
                pass
    except Exception as e:
        logger.warning(f"PropKa pKa analysis skipped/failed: {e}")
        
    # 2. Add missing hydrogens at specified pH using PDBFixer
    try:
        logger.info(f"Using PDBFixer to fix structure and add missing hydrogens at pH {ph}...")

        # Lazy import so that propka_utils can be imported even without pdbfixer
        # installed (e.g. when only running phases 1-2 on a minimal environment).
        try:
            from pdbfixer import PDBFixer  # noqa: PLC0415
        except ImportError as ie:
            raise RuntimeError(
                "pdbfixer is required for protonation correction but is not installed. "
                "Install it with: conda install -c conda-forge pdbfixer"
            ) from ie

        fixer = PDBFixer(filename=pdb_file)
        fixer.findMissingResidues()
        # Clear the missing residues dictionary to prevent adding unstructured N/C terminal tags
        # or missing loops that lack coordinates and can cause steric overlaps / template errors.
        fixer.missingResidues = {}
        fixer.findNonstandardResidues()
        fixer.replaceNonstandardResidues()
        fixer.removeHeterogens(keepWater=False)
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(ph)

        # Import PDBFile here so that propka_utils can be imported even when
        # OpenMM is not installed (phases 1-3 do not require it).
        try:
            from openmm.app import PDBFile
        except ImportError as ie:
            raise RuntimeError(
                "OpenMM is required to write the protonated PDB file but is not installed. "
                "Install it with: conda install -c conda-forge openmm"
            ) from ie

        with open(output_pdb, 'w') as f:
            PDBFile.writeFile(fixer.topology, fixer.positions, f, keepIds=True)

        logger.info(f"Protonation state correction complete. Saved to {output_pdb}")
        return output_pdb
    except Exception as e:
        logger.warning(f"Structure protonation correction failed: {e}. Using original PDB.")
        return pdb_file
