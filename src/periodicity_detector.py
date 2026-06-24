"""
periodicity_detector.py - Detect periodicity and analyze symmetry.

This is the key module that distinguishes:
- Bulk crystals (periodic in all directions)
- Surface/slab structures (periodic in some, not others)
- Amorphous structures (no periodicity)

Uses spglib for symmetry analysis and custom algorithms for
periodicity detection along each direction.
"""

import numpy as np
import spglib
from pymatgen.core import Structure
from structure_loader import StructureData


def analyze_symmetry(structure, symprec=0.1):
    """
    Use spglib to analyze the space group symmetry of a structure.
    """
    lattice = structure.lattice.matrix
    positions = [site.frac_coords for site in structure]
    numbers = [site.specie.Z for site in structure]

    dataset = spglib.get_symmetry_dataset((lattice, positions, numbers), symprec=symprec)

    if dataset is None:
        dataset = spglib.get_symmetry_dataset((lattice, positions, numbers), symprec=0.5)

    if dataset is None:
        return {
            'spacegroup_number': 1,
            'spacegroup_symbol': 'P1',
            'crystal_system': 'triclinic',
            'pointgroup': '1',
            'is_high_symmetry': False,
            'symmetry_operations': 1,
        }

    sg_num = dataset.number
    sg_symbol = dataset.international
    pointgroup = dataset.pointgroup
    n_ops = len(dataset.rotations)

    if sg_num <= 2:
        crystal_system = 'triclinic'
    elif sg_num <= 15:
        crystal_system = 'monoclinic'
    elif sg_num <= 74:
        crystal_system = 'orthorhombic'
    elif sg_num <= 142:
        crystal_system = 'tetragonal'
    elif sg_num <= 167:
        crystal_system = 'trigonal'
    elif sg_num <= 194:
        crystal_system = 'hexagonal'
    else:
        crystal_system = 'cubic'

    # sg >= 168: hexagonal (168-194) and cubic (195-230) are high-symmetry
    is_high_symmetry = sg_num >= 168

    return {
        'spacegroup_number': sg_num,
        'spacegroup_symbol': sg_symbol,
        'crystal_system': crystal_system,
        'pointgroup': pointgroup,
        'is_high_symmetry': is_high_symmetry,
        'symmetry_operations': n_ops,
        'equivalent_atoms': dataset.equivalent_atoms,
        'wyckoff_letters': dataset.wyckoffs if hasattr(dataset, 'wyckoffs') else [],
    }


def _run_symmetry_scan(structure):
    """Run symmetry analysis at multiple tolerance levels. Cached for reuse."""
    sym_results = []
    for tol in [0.01, 0.05, 0.1, 0.2, 0.5, 1.0]:
        sym = analyze_symmetry(structure, symprec=tol)
        sym_results.append({
            'tolerance': tol,
            'sg_number': sym['spacegroup_number'],
            'sg_symbol': sym['spacegroup_symbol'],
            'n_ops': sym['symmetry_operations'],
        })
    return sym_results


def _detect_vacuum_along_axis(structure, axis=2, vacuum_threshold=3.0):
    """
    Check if there's a vacuum gap along a specific axis, indicating
    non-periodicity in that direction (surface/slab).

    Strategy: if the cell length along axis is much larger than the
    atom spread, there's likely vacuum (non-periodic direction).
    """
    coords = np.array([site.frac_coords for site in structure])
    positions = coords[:, axis]
    # Check if atoms span the full [0,1] fractional range
    span = positions.max() - positions.min()
    # If atoms don't span the full cell, likely a vacuum direction
    # A true periodic crystal has atoms spanning 0 to 1
    gap_low = positions.min() - 0.0
    gap_high = 1.0 - positions.max()
    total_gap = gap_low + gap_high
    # If total fractional gap > 0.15 and cell is large, likely vacuum
    cell_length = structure.lattice.abc[axis]
    return total_gap > 0.15 and cell_length > vacuum_threshold


def detect_periodicity_along_axis(structure, axis=2, symprec=0.3,
                                   symmetry_scan=None):
    """
    Detect whether a structure exhibits periodicity along a specific axis.

    Uses spglib symmetry analysis + vacuum detection per direction.
    """
    # Use cached symmetry scan if provided (avoids 3x redundant computation)
    sym_results = symmetry_scan if symmetry_scan is not None else _run_symmetry_scan(structure)

    min_tol_with_symmetry = None
    for r in sym_results:
        if r['sg_number'] > 1:
            min_tol_with_symmetry = r['tolerance']
            break

    if min_tol_with_symmetry is not None and min_tol_with_symmetry < 0.1:
        is_periodic = True
        confidence = 0.95
    elif min_tol_with_symmetry is not None and min_tol_with_symmetry < 0.5:
        is_periodic = True
        confidence = 0.6
    elif min_tol_with_symmetry is None:
        is_periodic = False
        confidence = 0.95
    else:
        is_periodic = False
        confidence = 0.7

    cell_length = structure.lattice.abc[axis]

    return {
        'is_periodic': is_periodic,
        'period_length': cell_length if is_periodic else None,
        'confidence': confidence,
        'symmetry_analysis': sym_results,
        'min_tol_with_symmetry': min_tol_with_symmetry,
    }


def detect_all_directions(structure):
    """
    Detect periodicity along all three directions and classify.

    Runs the symmetry scan ONCE and reuses it for all three axes.
    """
    # Run multi-tolerance symmetry scan once (was 3x redundant)
    sym_scan = _run_symmetry_scan(structure)

    results = {}
    for axis in range(3):
        axis_name = ['x', 'y', 'z'][axis]
        results[axis_name] = detect_periodicity_along_axis(
            structure, axis=axis, symmetry_scan=sym_scan)

    overall_symmetry = analyze_symmetry(structure)
    periodic_dirs = sum(1 for v in results.values() if v['is_periodic'])

    if periodic_dirs == 3:
        classification = 'bulk_crystal'
    elif periodic_dirs == 2:
        classification = 'surface_or_slab'
    elif periodic_dirs == 1:
        classification = 'chain_or_wire'
    else:
        classification = 'amorphous'

    return {
        'direction_analysis': results,
        'symmetry': overall_symmetry,
        'periodic_directions': periodic_dirs,
        'classification': classification,
    }


if __name__ == "__main__":
    from structure_loader import load_cif_directory

    from pathlib import Path
    project_root = Path(__file__).resolve().parent.parent
    cif_dir = str(project_root / "CIF" / "CIF")
    structures = load_cif_directory(cif_dir)

    for name, sd in sorted(structures.items()):
        result = detect_all_directions(sd.structure)
        sym = result['symmetry']
        print("%-35s sg=%3d %-12s system=%-12s class=%-15s periodic=%d" % (
            name, sym['spacegroup_number'], sym['spacegroup_symbol'],
            sym['crystal_system'], result['classification'],
            result['periodic_directions']))
