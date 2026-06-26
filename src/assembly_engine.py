"""
assembly_engine.py — Take a parsed StructureSpec and assemble a 3D atomic structure.

Flow for each region:
  1. Generate base structure (crystal unit cell or amorphous from library)
  2. Make supercell to fill target volume
  3. Apply orientation rotation (crystal only)
  4. Center in xy, trim to box.xy
  5. Shift to z_offset, trim to thickness

After all regions: combine, delete conflicts, build final Structure.
"""

import re
import numpy as np
from typing import List
from pymatgen.core import Structure, Lattice

from json_spec_parser import (
    StructureSpec, RegionSpec, BoxSpec, get_lattice_constant
)
from structure_generator import PROTOTYPES, generate_crystal
from structure_library import StructureLibrary

COVALENT_RADII = {
    'H':0.31,'He':0.28,'Li':1.28,'Be':0.96,'B':0.84,'C':0.76,'N':0.71,'O':0.66,
    'F':0.57,'Ne':0.58,'Na':1.66,'Mg':1.41,'Al':1.21,'Si':1.11,'P':1.07,'S':1.05,
    'Cl':1.02,'Ar':1.06,'K':2.03,'Ca':1.76,'Sc':1.70,'Ti':1.60,'V':1.53,'Cr':1.39,
    'Mn':1.39,'Fe':1.32,'Co':1.26,'Ni':1.24,'Cu':1.32,'Zn':1.22,'Ga':1.22,'Ge':1.20,
    'As':1.19,'Se':1.20,'Br':1.20,'Kr':1.16,'Rb':2.20,'Sr':1.95,'Y':1.90,'Zr':1.75,
    'Nb':1.64,'Mo':1.54,'Tc':1.47,'Ru':1.46,'Rh':1.42,'Pd':1.39,'Ag':1.45,'Cd':1.44,
    'In':1.42,'Sn':1.39,'Sb':1.39,'Te':1.38,'I':1.39,'Xe':1.40,'Cs':2.44,'Ba':2.15,
    'La':2.07,'Hf':1.75,'Ta':1.70,'W':1.62,'Re':1.51,'Os':1.44,'Ir':1.41,'Pt':1.36,
    'Au':1.36,'Hg':1.32,'Tl':1.45,'Pb':1.46,'Bi':1.48,'Po':1.40,'Rn':1.50,
}

_library = None

def _get_library():
    global _library
    if _library is None:
        _library = StructureLibrary()
        _library.index()
    return _library


# ===== Orientation rotation =====

def _rotation_to_align_z(direction: np.ndarray) -> np.ndarray:
    d = direction / np.linalg.norm(direction)
    z = np.array([0.0, 0.0, 1.0])
    cross = np.cross(d, z)
    cross_norm = np.linalg.norm(cross)
    if cross_norm < 1e-10:
        return np.eye(3)
    cross = cross / cross_norm
    dot = np.dot(d, z)
    angle = np.arccos(np.clip(dot, -1.0, 1.0))
    K = np.array([
        [0, -cross[2], cross[1]],
        [cross[2], 0, -cross[0]],
        [-cross[1], cross[0], 0],
    ])
    return np.eye(3) + np.sin(angle) * K + (1 - np.cos(angle)) * (K @ K)


def _miller_to_cartesian(hkl: List[int], lattice: Lattice) -> np.ndarray:
    recip = lattice.reciprocal_lattice_crystallographic
    vec_frac = np.array(hkl, dtype=float)
    vec_cart = recip.get_cartesian_coords(vec_frac)
    return vec_cart / np.linalg.norm(vec_cart)


# ===== Region generation (returns raw coords + species, no Structure) =====

def _generate_crystal_region(region: RegionSpec, box: BoxSpec):
    """Return (coords_Nx3, species_list) for a crystal slab."""

    prot = region.prototype
    if prot is None:
        prot = 'fcc'

    proto_map = {
        'diamond': 'diamond', 'fcc': 'fcc', 'bcc': 'bcc', 'hcp': 'hcp',
        'rock_salt': 'rock_salt', 'zincblende': 'zincblende',
        'wurtzite': 'wurtzite', 'fluorite': 'fluorite',
        'perovskite': 'perovskite', 'corundum': 'corundum',
        'rutile': 'rutile', 'spinel': 'spinel', 'graphite': 'graphite',
    }
    proto_name = proto_map.get(prot.replace('-', '_'), 'fcc')

    from structure_generator import CrystalSpec
    spec = CrystalSpec(composition=region.composition, prototype=proto_name)
    try:
        unit_cell = generate_crystal(spec)
    except Exception:
        from pymatgen.core import Structure, Lattice, Element
        el = Element(region.composition)
        unit_cell = Structure.from_spacegroup(221, Lattice.cubic(4.0), [el], [[0,0,0]])

    # Auto supercell
    sc = region.supercell
    if sc is None:
        lat = unit_cell.lattice
        xp = max(abs(lat.matrix[:, 0].max()), 1.0)
        yp = max(abs(lat.matrix[:, 1].max()), 1.0)
        zp = max(abs(lat.matrix[:, 2].max()), 1.0)
        nx = max(1, int(np.ceil(box.xy[0] / xp + 1)))
        ny = max(1, int(np.ceil(box.xy[1] / yp + 1)))
        nz = max(1, int(np.ceil(region.thickness / zp + 1)))
        sc = [nx, ny, nz]
    unit_cell.make_supercell(sc)

    # Get raw coords
    coords = np.array(unit_cell.cart_coords)
    species = [str(site.specie) for site in unit_cell]

    # Orientation rotation
    if region.orientation:
        hkl = region.orientation
        direction = _miller_to_cartesian(hkl, unit_cell.lattice)
        R = _rotation_to_align_z(direction)
        coords = coords @ R.T

    # Center in xy
    coords[:, 0] -= coords[:, 0].mean()
    coords[:, 1] -= coords[:, 1].mean()

    # Trim xy to box
    hx, hy = box.xy[0] / 2, box.xy[1] / 2
    mask = (np.abs(coords[:, 0]) < hx) & (np.abs(coords[:, 1]) < hy)
    if mask.sum() >= 4:
        coords = coords[mask]
        species = [species[i] for i in range(len(mask)) if mask[i]]

    # Trim z to [0, thickness]
    z_min = coords[:, 2].min()
    coords[:, 2] -= z_min
    mask = (coords[:, 2] >= 0) & (coords[:, 2] < region.thickness)
    if mask.sum() >= 4:
        coords = coords[mask]
        species = [species[i] for i in range(len(mask)) if mask[i]]

    return coords, species


def _get_amorphous_structure(lib, composition):
    """Find an amorphous structure. Falls back to crystal, then keyword."""
    entry = lib.get_amorphous(composition)
    if entry is not None:
        return Structure.from_file(entry.filepath), entry.name

    results = lib.search(query=composition, structure_type='amorphous')
    if results:
        entry = results[0]
        return Structure.from_file(entry.filepath), entry.name

    entry = lib.get_crystal(composition)
    if entry is not None:
        return Structure.from_file(entry.filepath), entry.name

    results = lib.search(composition=composition)
    if results:
        entry = results[0]
        return Structure.from_file(entry.filepath), entry.name

    # Last resort: element keyword
    elements = re.findall(r'[A-Z][a-z]?', composition)
    for el in elements:
        results = lib.search(query=el)
        if results:
            amorph = [e for e in results if e.structure_type == 'amorphous']
            entry = amorph[0] if amorph else results[0]
            return Structure.from_file(entry.filepath), entry.name

    raise ValueError(
        "No structure found for " + composition + ". "
        "Available: " + ", ".join(lib.list_compositions())
    )


def _generate_amorphous_region(region: RegionSpec, box: BoxSpec):
    """Return (coords_Nx3, species_list) for an amorphous slab."""

    lib = _get_library()
    base_struct, name = _get_amorphous_structure(lib, region.composition)

    target_volume = box.xy[0] * box.xy[1] * region.thickness
    base_volume = base_struct.lattice.volume
    n_copies = max(1, int(np.ceil(target_volume / base_volume * 1.5)))
    n_xyz = int(np.ceil(n_copies ** (1/3)))
    base_struct.make_supercell([n_xyz, n_xyz, n_xyz])

    coords = np.array(base_struct.cart_coords)
    species = [str(site.specie) for site in base_struct]

    # Random rotation
    from scipy.spatial.transform import Rotation
    rot = Rotation.random()
    coords = coords @ rot.as_matrix().T

    # Center in xy
    coords[:, 0] -= coords[:, 0].mean()
    coords[:, 1] -= coords[:, 1].mean()

    # Trim xy
    hx, hy = box.xy[0] / 2, box.xy[1] / 2
    mask = (np.abs(coords[:, 0]) < hx) & (np.abs(coords[:, 1]) < hy)
    if mask.sum() >= 4:
        coords = coords[mask]
        species = [species[i] for i in range(len(mask)) if mask[i]]

    # Trim z to [0, thickness]
    z_min = coords[:, 2].min()
    coords[:, 2] -= z_min
    mask = (coords[:, 2] >= 0) & (coords[:, 2] < region.thickness)
    if mask.sum() >= 4:
        coords = coords[mask]
        species = [species[i] for i in range(len(mask)) if mask[i]]

    return coords, species


# ===== Conflict resolution =====

def _resolve_conflicts(all_coords, all_species, region_ids, box: BoxSpec):
    from scipy.spatial import KDTree
    tree = KDTree(all_coords)
    pairs = tree.query_pairs(r=3.0)
    to_delete = set()
    for i, j in pairs:
        if region_ids[i] == region_ids[j]:
            continue
        ri = COVALENT_RADII.get(str(all_species[i]), 0.7)
        rj = COVALENT_RADII.get(str(all_species[j]), 0.7)
        d = np.linalg.norm(all_coords[i] - all_coords[j])
        if d < (ri + rj) * box.conflict_cutoff:
            is_i_a = region_ids[i].startswith('amorphous_')
            is_j_a = region_ids[j].startswith('amorphous_')
            if box.conflict_preference == 'amorphous':
                if is_i_a and not is_j_a:
                    to_delete.add(i)
                elif is_j_a and not is_i_a:
                    to_delete.add(j)
                elif is_i_a:
                    to_delete.add(i)
                else:
                    to_delete.add(i)
    return to_delete


# ===== Main assembly =====

def assemble(spec: StructureSpec) -> Structure:
    z_offset = 0.0
    all_coords = []
    all_species = []
    all_region_ids = []

    for i, region in enumerate(spec.regions):
        if i > 0:
            z_offset += spec.regions[i-1].gap_above

        if region.type == 'crystal':
            coords, species = _generate_crystal_region(region, spec.box)
        else:
            coords, species = _generate_amorphous_region(region, spec.box)

        # Shift to global z position
        coords[:, 2] += z_offset

        all_coords.append(coords)
        all_species.extend(species)
        all_region_ids.extend([region.type + '_' + region.id] * len(species))

        z_offset += region.thickness

    # Stack all atoms
    if all_coords:
        all_coords = np.vstack(all_coords)
    else:
        all_coords = np.empty((0, 3))

    # Resolve conflicts
    if spec.box.delete_conflicts and len(all_coords) > 0:
        to_delete = _resolve_conflicts(
            all_coords, all_species, all_region_ids, spec.box
        )
        if to_delete:
            keep = [i for i in range(len(all_coords)) if i not in to_delete]
            all_coords = all_coords[keep]
            all_species = [all_species[i] for i in keep]

    # Build final Structure with a box big enough
    z_max = all_coords[:, 2].max() if len(all_coords) > 0 else 0
    total_z = z_max + spec.box.vacuum
    box_size = max(spec.box.xy[0] * 1.5, spec.box.xy[1] * 1.5, total_z, 40.0)

    # Build structure FROM CARTESIAN — but we need fractional coords for a proper lattice.
    # Use a triclinic box that exactly fits our Cartesian coords without wrapping.
    final_lattice = Lattice.from_parameters(
        a=box_size, b=box_size, c=box_size,
        alpha=90, beta=90, gamma=90,
    )

    # Convert Cartesian to fractional (will be correct since box > all coords)
    # pymatgen's Structure with coords_are_cartesian=True does this internally
    result = Structure(
        final_lattice, all_species, all_coords,
        coords_are_cartesian=True
    )
    return result


def assemble_from_json(json_data: dict) -> Structure:
    from json_spec_parser import parse_json_spec
    spec = parse_json_spec(json_data)
    return assemble(spec)
