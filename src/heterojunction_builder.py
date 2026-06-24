"""
heterojunction_builder.py - Build test heterojunction structures.

Creates known heterojunctions by stacking two materials along the z-axis,
adding vacuum gap, and writing POSCAR/CIF files.

This gives us ground-truth test cases: we know exactly what materials
and faces went into each junction, so we can validate the pipeline's
ability to read them back.
"""

import numpy as np
from pymatgen.core import Structure, Lattice
from pathlib import Path


def build_slab_from_structure(structure, miller_index, min_thickness,
                                vacuum=10.0, center_slab=True):
    """
    Build a slab (surface) from a bulk structure along a given Miller index.

    Returns a pymatgen Structure with:
    - periodic in x, y (surface directions)
    - non-periodic in z (has vacuum)
    """
    from pymatgen.core.surface import SlabGenerator

    sg = SlabGenerator(
        initial_structure=structure,
        miller_index=miller_index,
        min_slab_size=min_thickness,
        min_vacuum_size=vacuum,
        center_slab=center_slab,
        lll_reduce=True,
    )

    slabs = sg.get_slabs()
    if not slabs:
        raise ValueError("Could not generate slab for %s along (%s)" % (
            structure.composition, miller_index))

    # Return the first (most symmetric) slab
    return slabs[0]


def stack_structures(structure1, structure2, gap=3.0):
    """
    Stack two structures along the z-axis with a gap between them.

    Both structures should have similar x-y lattice dimensions.
    The second structure is shifted up by the height of the first + gap.
    """
    # Get lattice and coords of both structures
    lat1 = structure1.lattice
    lat2 = structure2.lattice

    # Use the larger lattice as the common lattice
    # Match a, b dimensions (roughly)
    a = max(lat1.abc[0], lat2.abc[0])
    b = max(lat1.abc[1], lat2.abc[1])

    # Get z dimensions
    z1 = lat1.abc[2]
    z2 = lat2.abc[2]

    # New cell: same a, b, combined c + gap
    c_total = z1 + z2 + gap

    # Build combined structure
    # Use lattice that preserves angles from structure1
    new_matrix = np.array([
        [a, 0, 0],
        [0, b, 0],
        [0, 0, c_total]
    ])

    new_lattice = Lattice(new_matrix)

    # Collect atoms from both structures, shifting structure2 up
    all_species = []
    all_coords = []

    coords1 = np.array([site.coords for site in structure1])
    species1 = [site.specie.symbol for site in structure1]

    coords2 = np.array([site.coords for site in structure2])
    species2 = [site.specie.symbol for site in structure2]

    # Shift structure2 atoms by z1 + gap
    shift = z1 + gap
    coords2_shifted = coords2.copy()
    coords2_shifted[:, 2] += shift

    # Convert Cartesian to fractional coords in new lattice
    for i, sp in enumerate(species1):
        frac = new_lattice.get_fractional_coords(coords1[i])
        all_species.append(sp)
        all_coords.append(frac)

    for i, sp in enumerate(species2):
        frac = new_lattice.get_fractional_coords(coords2_shifted[i])
        all_species.append(sp)
        all_coords.append(frac)

    combined = Structure(new_lattice, all_species, all_coords)
    # Make PBC only in x, y (not z — surface/heterojunction)

    return combined


def build_crystal_amorphous_heterojunction(
    crystal_structure, amorphous_structure,
    crystal_miller=(1, 1, 1), crystal_thickness=8.0,
    gap=2.0, vacuum=10.0
):
    """
    Build a heterojunction between a crystal surface and an amorphous layer.

    Steps:
    1. Cut a slab from the crystal along the given Miller index
    2. Stack the amorphous structure on top
    3. Add vacuum on both sides (or just on top)

    Returns a dict with:
    - structure: the combined pymatgen Structure
    - info: dict describing what we built (ground truth)
    """
    from pymatgen.core.surface import SlabGenerator

    # Step 1: Generate crystal slab
    sg = SlabGenerator(
        initial_structure=crystal_structure,
        miller_index=crystal_miller,
        min_slab_size=crystal_thickness,
        min_vacuum_size=gap + vacuum,
        center_slab=True,
        lll_reduce=True,
    )

    slabs = sg.get_slabs()
    if not slabs:
        raise ValueError("Could not generate slab for %s along (%s)" % (
            crystal_structure.composition, crystal_miller))

    crystal_slab = slabs[0]

    # Step 2: Match amorphous structure's xy dimensions to slab
    # (rescale amorphous cell to match)
    slab_a = crystal_slab.lattice.abc[0]
    slab_b = crystal_slab.lattice.abc[1]

    # Scale amorphous to match
    scale_a = slab_a / amorphous_structure.lattice.abc[0]
    scale_b = slab_b / amorphous_structure.lattice.abc[1]

    # Create scaled amorphous
    scaled_matrix = amorphous_structure.lattice.matrix.copy()
    scaled_matrix[0] *= scale_a
    scaled_matrix[1] *= scale_b
    scaled_lattice = Lattice(scaled_matrix)

    amorph_scaled = Structure(
        scaled_lattice,
        [site.specie.symbol for site in amorphous_structure],
        [site.frac_coords for site in amorphous_structure],
    )

    # Step 3: Stack
    # Shift amorphous layer on top of crystal slab
    crystal_z = crystal_slab.lattice.abc[2]
    gap_offset = 2.0  # gap between crystal and amorphous

    total_z = crystal_z + gap_offset + amorph_scaled.lattice.abc[2] + vacuum

    new_matrix = np.array([
        [slab_a, crystal_slab.lattice.matrix[0, 1], 0],
        [crystal_slab.lattice.matrix[1, 0], slab_b, 0],
        [0, 0, total_z]
    ])

    # For simplicity, use a rectangular cell
    new_matrix = np.array([
        [slab_a, 0, 0],
        [0, slab_b, 0],
        [0, 0, total_z]
    ])
    new_lattice = Lattice(new_matrix)

    all_species = []
    all_coords = []

    # Crystal slab atoms
    for site in crystal_slab:
        cart = site.coords
        frac = new_lattice.get_fractional_coords(cart)
        all_species.append(site.specie.symbol)
        all_coords.append(frac)

    # Amorphous atoms (shifted up)
    for site in amorph_scaled:
        cart = site.coords.copy()
        cart[2] += crystal_z + gap_offset  # shift z
        frac = new_lattice.get_fractional_coords(cart)
        all_species.append(site.specie.symbol)
        all_coords.append(frac)

    combined = Structure(new_lattice, all_species, all_coords)

    # Ground truth info
    info = {
        'type': 'heterojunction',
        'material1': str(crystal_structure.composition.reduced_formula),
        'material1_structure': 'crystal',
        'material1_miller': crystal_miller,
        'material2': str(amorphous_structure.composition.reduced_formula),
        'material2_structure': 'amorphous',
        'crystal_thickness': crystal_thickness,
        'gap': gap_offset,
        'vacuum': vacuum,
        'total_z': total_z,
    }

    return {
        'structure': combined,
        'info': info,
    }


def build_simple_heterojunction_test(cif_dir, output_dir):
    """
    Build a few simple heterojunctions for testing the pipeline.
    """
    from structure_loader import load_cif_directory

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    structures = load_cif_directory(cif_dir)

    # 1. Diamond-Si (111) slab + amorphous-SiO2
    print("Building Si(111)/a-SiO2 heterojunction...")
    crystal_si = structures['diamond-Si'].structure
    amorph_sio2 = structures['amorphous-SiO2-mp-1244945'].structure

    try:
        hj = build_crystal_amorphous_heterojunction(
            crystal_si, amorph_sio2,
            crystal_miller=(1, 1, 1),
            crystal_thickness=6.0,
            gap=2.0, vacuum=15.0
        )
        hj['structure'].to(filename=str(output_dir / 'Si111_aSiO2.cif'), fmt="cif")
        print("  OK: %d atoms" % len(hj['structure']))
        print("  Info:", hj['info'])
    except Exception as e:
        print("  Failed:", e)

    # 2. Diamond-Si (100) slab + amorphous-Si
    print("Building Si(100)/a-Si heterojunction...")
    amorph_si = structures['amorphous-Si-mp-1245041'].structure

    try:
        hj = build_crystal_amorphous_heterojunction(
            crystal_si, amorph_si,
            crystal_miller=(1, 0, 0),
            crystal_thickness=6.0,
            gap=2.0, vacuum=15.0
        )
        hj['structure'].to(filename=str(output_dir / 'Si100_aSi.cif'), fmt="cif")
        print("  OK: %d atoms" % len(hj['structure']))
        print("  Info:", hj['info'])
    except Exception as e:
        print("  Failed:", e)

    # 3. TiN (100) slab + amorphous-HfO2
    print("Building TiN(100)/a-HfO2 heterojunction...")
    crystal_tin = structures['rock-salt-TiN'].structure
    amorph_hfo2 = structures['amorphous-HfO2-mp-1245112'].structure

    try:
        hj = build_crystal_amorphous_heterojunction(
            crystal_tin, amorph_hfo2,
            crystal_miller=(1, 0, 0),
            crystal_thickness=6.0,
            gap=2.0, vacuum=15.0
        )
        hj['structure'].to(filename=str(output_dir / 'TiN100_aHfO2.cif'), fmt="cif")
        print("  OK: %d atoms" % len(hj['structure']))
        print("  Info:", hj['info'])
    except Exception as e:
        print("  Failed:", e)


if __name__ == "__main__":
    from pathlib import Path
    project_root = Path(__file__).resolve().parent.parent
    cif_dir = str(project_root / "CIF" / "CIF")
    output_dir = str(project_root / "Heterojunctions")
    build_simple_heterojunction_test(cif_dir, output_dir)
