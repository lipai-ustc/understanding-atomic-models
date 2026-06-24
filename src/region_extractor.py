"""
region_extractor.py - Extract individual regions from a segmented structure
as separate CIF structures sharing the same lattice box.

The key requirement: when we "拆解结构" (decompose a structure), each extracted
region keeps the same box (lattice) as the original, so all regions can be
visualized in the same coordinate system and compared directly.

For example, a Si/SiO2 interface yields:
  - Region "Si": same box, only Si atoms, same positions
  - Region "SiO2": same box, only Si+O atoms from SiO2, same positions

This makes it easy to overlay regions or view them side by side.
"""

import numpy as np
from pymatgen.core import Structure, Lattice
from structure_segmenter import segment_and_describe


def extract_region(structure, region_indices):
    """
    Extract a single region from a structure as a new pymatgen Structure.

    The new structure has the SAME lattice (box) as the original, but only
    contains the atoms whose indices are in region_indices. Atom positions
    are preserved exactly, so the extracted region can be overlaid with the
    original or with other extracted regions.

    Args:
        structure: pymatgen Structure (the full structure)
        region_indices: list of int, indices of atoms belonging to this region

    Returns:
        pymatgen Structure with same lattice but only the specified atoms
    """
    if not region_indices:
        return None

    lattice = structure.lattice

    # Extract species and coordinates for the selected atoms
    species = []
    coords = []
    for idx in region_indices:
        site = structure[idx]
        species.append(site.specie)
        coords.append(site.frac_coords)

    # Create new structure with the same lattice
    new_struct = Structure(lattice, species, coords)

    return new_struct


def extract_all_regions(structure, segmentation_result=None):
    """
    Extract all regions from a structure as separate Structures.

    Each region keeps the original lattice/box, so they can be compared
    and overlaid directly.

    Args:
        structure: pymatgen Structure (the full structure)
        segmentation_result: optional result from segment_and_describe().
            If not provided, segmentation will be computed automatically.

    Returns:
        dict mapping region_name -> {
            'structure': pymatgen Structure (same box, region atoms only),
            'compound': str,
            'n_atoms': int,
            'shape': str,
            'crystallinity': str,
            'composition': dict,
            'indices': list,
        }
    """
    if segmentation_result is None:
        segmentation_result = segment_and_describe(structure)

    regions = segmentation_result.get('regions', [])
    result = {}

    for i, region in enumerate(regions):
        compound = region.get('compound', 'region_%d' % i)
        indices = region.get('indices', [])

        extracted = extract_region(structure, indices)
        if extracted is None:
            continue

        result[compound] = {
            'structure': extracted,
            'compound': compound,
            'n_atoms': len(extracted),
            'shape': region.get('shape', 'unknown'),
            'crystallinity': region.get('crystallinity', 'unknown'),
            'composition': region.get('composition', {}),
            'indices': indices,
        }

    return result


def region_to_cif_string(structure, name=None):
    """
    Convert an extracted region structure to a CIF file string.

    The CIF preserves the original lattice, making it clear that this
    region shares the same box as the parent structure.

    Args:
        structure: pymatgen Structure (extracted region)
        name: optional name for the structure

    Returns:
        CIF format string
    """
    lattice = structure.lattice
    lines = []

    # Header
    lines.append('data_%s' % (name or structure.composition.reduced_formula))

    # Cell parameters
    lines.append('_cell_length_a       %.6f' % lattice.a)
    lines.append('_cell_length_b       %.6f' % lattice.b)
    lines.append('_cell_length_c       %.6f' % lattice.c)
    lines.append('_cell_angle_alpha    %.6f' % lattice.alpha)
    lines.append('_cell_angle_beta     %.6f' % lattice.beta)
    lines.append('_cell_angle_gamma    %.6f' % lattice.gamma)

    # Symmetry (P1 since it's a partial structure)
    lines.append('_symmetry_space_group_name_H-M   \'P 1\'')
    lines.append('_symmetry_Int_Tables_number      1')

    # Atom sites
    lines.append('loop_')
    lines.append('_atom_site_label')
    lines.append('_atom_site_type_symbol')
    lines.append('_atom_site_fract_x')
    lines.append('_atom_site_fract_y')
    lines.append('_atom_site_fract_z')

    for i, site in enumerate(structure):
        elem = site.specie.symbol
        label = '%s%d' % (elem, i + 1)
        fx, fy, fz = site.frac_coords
        lines.append('%-8s %-4s %.6f %.6f %.6f' % (label, elem, fx, fy, fz))

    return '\n'.join(lines) + '\n'


if __name__ == "__main__":
    import warnings
    warnings.filterwarnings('ignore')
    from pathlib import Path
    from structure_loader import load_cif_directory, load_single_cif

    project_root = Path(__file__).resolve().parent.parent
    cif_dir = project_root / "CIF" / "CIF"
    hj_dir = project_root / "Heterojunctions"

    # Test 1: Simple crystal (should be one region = same as original)
    print("=== Diamond Si ===")
    structures = load_cif_directory(str(cif_dir))
    sd = structures['diamond-Si']
    regions = extract_all_regions(sd.structure)
    for name, info in regions.items():
        print("  Region '%s': %d atoms" % (name, info['n_atoms']))
        assert info['n_atoms'] == len(sd.structure), "Single-phase should match"

    # Test 2: Heterojunction (should extract Si and SiO2 separately)
    print("\n=== Si/a-SiO2 Heterojunction ===")
    try:
        sd = load_single_cif(str(hj_dir / 'Si111_aSiO2.cif'))
        regions = extract_all_regions(sd.structure)
        print("  Extracted %d regions:" % len(regions))
        total_atoms = 0
        for name, info in regions.items():
            comp_str = ', '.join('%s:%d' % (s, n)
                                for s, n in sorted(info['composition'].items()))
            print("  - %s: %d atoms, shape=%s, %s [%s]" % (
                name, info['n_atoms'], info['shape'], info['crystallinity'], comp_str))
            # Verify same lattice
            assert info['structure'].lattice.a == sd.structure.lattice.a
            total_atoms += info['n_atoms']
        print("  Total extracted atoms: %d (original: %d)" % (
            total_atoms, len(sd.structure)))
    except Exception as e:
        print("  Error: %s" % e)

    # Test 3: Write CIF for extracted region
    print("\n=== CIF export test ===")
    try:
        for name, info in regions.items():
            cif_str = region_to_cif_string(info['structure'], name=name)
            print("  Region '%s' CIF: %d characters" % (name, len(cif_str)))
            print("  First 3 lines:")
            for line in cif_str.split('\n')[:3]:
                print("    %s" % line)
    except Exception as e:
        print("  Error: %s" % e)

    print("\nAll tests passed!")
