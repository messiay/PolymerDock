import os
import tempfile
import logging
from concurrent.futures import ThreadPoolExecutor, as_completed
from rdkit.Chem import MolToPDBBlock
from src.scanner import scan_catalytic_viability
from src.docking import dock_anchor, slice_polymer_fragment
from src.utils import save_complex

logger = logging.getLogger('simdock')


def _check_processivity_at_position(start, full_polymer, enzyme_pdb, center,
                                    enzyme_data, config, anchor_length, atoms_per_monomer):
    """
    Worker: docks and catalytic-filters a single anchor window at position `start`.
    Returns a productive-site dict or None.
    """
    try:
        window = slice_polymer_fragment(full_polymer, start, anchor_length, atoms_per_monomer)
        poses = dock_anchor(window, enzyme_pdb, center, config)

        for pose in poses:
            # We must save the full complex (enzyme + docked pose) for the catalytic scan.
            with tempfile.NamedTemporaryFile(
                suffix='.pdb', delete=False
            ) as f:
                tmp_name = f.name

            try:
                save_complex(enzyme_pdb, pose, tmp_name)
                verdict, dist = scan_catalytic_viability(tmp_name, enzyme_data, config)
                if verdict == 'PASS':
                    logger.info(
                        f"  Processivity: Position {start} is PRODUCTIVE (dist {dist:.2f} A)"
                    )
                    return {'position': start, 'distance': float(dist)}
            finally:
                try:
                    os.unlink(tmp_name)
                except OSError:
                    pass

    except Exception as e:
        logger.warning(f"Processivity check failed at monomer {start}: {e}")

    return None


def estimate_processivity(full_polymer, enzyme_pdb, cleavage_position,
                          enzyme_data, config, chain_length=None, atoms_per_monomer=None):
    """
    Estimates the processivity of the enzyme on the given polymer chain.
    Calculates the number of predicted productive downstream rebinding sites.
    Docking at each window position is run in parallel via ThreadPoolExecutor
    (docking is I/O-bound via subprocess, so threading is efficient here).
    """
    from src.builder import get_active_site_center

    if chain_length is None:
        chain_length = config['docking'].get('chain_length', 6)
    anchor_length = config['docking'].get('anchor_length', 3)

    if atoms_per_monomer is None:
        atoms_per_monomer = full_polymer.GetNumAtoms() // chain_length

    center = get_active_site_center(enzyme_pdb, enzyme_data['catalytic_residues'])

    # Downstream window positions to scan
    start_pos = cleavage_position + 1
    end_pos = chain_length - anchor_length + 1
    positions = list(range(start_pos, end_pos))

    logger.info(
        f"Estimating processivity: scanning {len(positions)} positions "
        f"({start_pos}..{end_pos - 1}) in parallel..."
    )

    productive_sites = []

    if not positions:
        return {
            'processivity_score': 0,
            'productive_sites': [],
            'positions_checked': 0,
        }

    # One thread per position — safe because each call uses an independent subprocess + tempfile
    max_workers = max(1, len(positions))
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        futures = {
            executor.submit(
                _check_processivity_at_position,
                start, full_polymer, enzyme_pdb, center,
                enzyme_data, config, anchor_length, atoms_per_monomer
            ): start
            for start in positions
        }

        for future in as_completed(futures):
            result = future.result()
            if result is not None:
                productive_sites.append(result)

    # Sort by chain position for deterministic, human-readable output
    productive_sites.sort(key=lambda x: x['position'])

    return {
        'processivity_score': len(productive_sites),
        'productive_sites': productive_sites,
        'positions_checked': max(0, end_pos - start_pos),
    }
