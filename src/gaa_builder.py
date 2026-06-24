"""
gaa_builder.py - Build a GAA (Gate-All-Around) test structure.

GAA structure: cylindrical Si channel surrounded by SiO2 shell
surrounded by HfO2 shell.

This tests whether shape recognition can identify concentric shells.
"""

import numpy as np
from pymatgen.core import Structure, Lattice
from pathlib import Path


def build_gaa_structure(si_radius=5.0, sio2_inner=5.0, sio2_outer=8.0,
                          hfo2_inner=8.0, hfo2_outer=10.0,
                          height=15.0, cell_padding=2.0):
    """
    Build a GAA-like structure with concentric cylindrical shells.

    Parameters:
    - si_radius: radius of Si core cylinder
    - sio2_inner/outer: inner/outer radius of SiO2 shell
    - hfo2_inner/outer: inner/outer radius of HfO2 shell
    - height: height of the channel along z
    - cell_padding: extra space around the outermost shell

    Returns pymatgen Structure with ground-truth info.
    """
    # Total cell size
    total_radius = hfo2_outer + cell_padding
    cell_x = 2 * total_radius
    cell_y = 2 * total_radius
    cell_z = height

    # Build lattice (orthorhombic, large box)
    lattice = Lattice(np.array([
        [cell_x, 0, 0],
        [0, cell_y, 0],
        [0, 0, cell_z]
    ]))

    # Place atoms in each shell
    # Si core: crystalline diamond-like arrangement in cylinder
    # SiO2 shell: amorphous-like random positions
    # HfO2 shell: amorphous-like random positions

    all_species = []
    all_coords = []

    z_center = cell_z / 2
    xy_center = np.array([cell_x/2, cell_y/2])

    # Si core: place atoms in diamond lattice positions within cylinder
    # Use a simple grid + offset pattern
    spacing = 2.35 / 2  # half the nearest-neighbor distance in Si
    nx = int(np.ceil(cell_x / spacing))
    ny = int(np.ceil(cell_y / spacing))
    nz = int(np.ceil(cell_z / spacing))

    si_atoms = []
    for iz in range(nz):
        for iy in range(ny):
            for ix in range(nx):
                # Two sublattices (diamond structure)
                for sublattice in [0, 1]:
                    x = ix * spacing + (sublattice * spacing/2) + spacing/4
                    y = iy * spacing + (sublattice * spacing/2) + spacing/4
                    z = iz * spacing + (sublattice * spacing/2) + spacing/4

                    # Check if inside Si core cylinder
                    r_xy = np.sqrt((x - xy_center[0])**2 + (y - xy_center[1])**2)
                    if r_xy < si_radius and 0 < z < cell_z:
                        frac = lattice.get_fractional_coords([x, y, z])
                        si_atoms.append(frac)

    # SiO2 shell: random positions between sio2_inner and sio2_outer
    n_sio2 = 80  # reasonable number for amorphous shell
    sio2_atoms = []
    for _ in range(n_sio2):
        r = np.random.uniform(sio2_inner, sio2_outer)
        theta = np.random.uniform(0, 2*np.pi)
        x = xy_center[0] + r * np.cos(theta)
        y = xy_center[1] + r * np.sin(theta)
        z = np.random.uniform(spacing, cell_z - spacing)
        frac = lattice.get_fractional_coords([x, y, z])
        sio2_atoms.append(('Si', frac))
        sio2_atoms.append(('O', frac))  # 1:2 ratio approximately

    # Actually, SiO2 should have Si:O = 1:2
    sio2_atoms_final = []
    for i in range(n_sio2):
        r = np.random.uniform(sio2_inner, sio2_outer)
        theta = np.random.uniform(0, 2*np.pi)
        x = xy_center[0] + r * np.cos(theta)
        y = xy_center[1] + r * np.sin(theta)
        z = np.random.uniform(spacing, cell_z - spacing)
        frac = lattice.get_fractional_coords([x, y, z])
        sio2_atoms_final.append(('Si', frac))
        # Place 2 O atoms near each Si
        for offset in [0.16, -0.16]:
            o_frac = list(frac)
            o_frac[0] += offset * np.random.choice([-1, 1])
            o_frac[1] += offset * np.random.choice([-1, 1])
            sio2_atoms_final.append(('O', o_frac))

    # HfO2 shell: random positions between hfo2_inner and hfo2_outer
    n_hfo2 = 50
    hfo2_atoms_final = []
    for i in range(n_hfo2):
        r = np.random.uniform(hfo2_inner, hfo2_outer)
        theta = np.random.uniform(0, 2*np.pi)
        x = xy_center[0] + r * np.cos(theta)
        y = xy_center[1] + r * np.sin(theta)
        z = np.random.uniform(spacing, cell_z - spacing)
        frac = lattice.get_fractional_coords([x, y, z])
        hfo2_atoms_final.append(('Hf', frac))
        for offset in [0.15, -0.15]:
            o_frac = list(frac)
            o_frac[0] += offset * np.random.choice([-1, 1])
            o_frac[1] += offset * np.random.choice([-1, 1])
            hfo2_atoms_final.append(('O', o_frac))

    # Build complete structure
    species = []
    coords = []

    # Si core
    for frac in si_atoms:
        species.append('Si')
        coords.append(frac)

    # SiO2 shell
    for sp, frac in sio2_atoms_final:
        species.append(sp)
        coords.append(frac)

    # HfO2 shell
    for sp, frac in hfo2_atoms_final:
        species.append(sp)
        coords.append(frac)

    structure = Structure(lattice, species, coords)

    info = {
        'type': 'GAA',
        'si_core_radius': si_radius,
        'sio2_shell_inner': sio2_inner,
        'sio2_shell_outer': sio2_outer,
        'hfo2_shell_inner': hfo2_inner,
        'hfo2_shell_outer': hfo2_outer,
        'height': height,
        'n_si_core': len(si_atoms),
        'n_sio2_shell': len(sio2_atoms_final),
        'n_hfo2_shell': len(hfo2_atoms_final),
    }

    return structure, info


if __name__ == "__main__":
    structure, info = build_gaa_structure()

    output_dir = Path(__file__).resolve().parent.parent / "Heterojunctions"
    output_dir.mkdir(parents=True, exist_ok=True)

    structure.to(filename=str(output_dir / 'GAA_Si_SiO2_HfO2.cif'), fmt="cif")
    print("Built GAA structure: %d atoms" % len(structure))
    print("Info:", info)
