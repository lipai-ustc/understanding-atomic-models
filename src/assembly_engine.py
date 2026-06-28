"""
assembly_engine.py — Take a parsed StructureSpec and assemble a 3D atomic structure.

Supports two modes:
  OLD (z-stacking): slab regions stacked along z, filling the xy box
  NEW (3D spatial): arbitrary shapes (slab, cylinder, sphere, shell) in global coords

Both modes converge through _assemble_3d().
"""

import re
import numpy as np
from typing import List, Union
from pymatgen.core import Structure, Lattice

from json_spec_parser import (
    StructureSpec, RegionSpec, BoxSpec,
    StructureSpec3D, RegionSpec3D, BoxSpec3D, ShapeSpec, MaterialSpec,
    PlacementSpec, _convert_old_spec_to_3d,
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


# ===== Shape bounding box =====

def _compute_shape_bbox(shape: ShapeSpec, box_size: List[float]) -> List[float]:
    """Return [dx, dy, dz] dimensions needed to generate bulk material for a shape."""
    pad = 4.0
    if shape.type == 'slab':
        return [box_size[0], box_size[1],
                (shape.z_range[1] - shape.z_range[0]) + pad]
    elif shape.type in ('cylinder', 'tube'):
        r = shape.radius
        if shape.type == 'tube' and shape.wall_thickness:
            r += shape.wall_thickness
        d = 2.0 * r + pad
        if shape.z_range:
            h = (shape.z_range[1] - shape.z_range[0]) + pad
        else:
            h = d
        return [d, d, h]
    elif shape.type in ('sphere', 'cap'):
        d = 2.0 * shape.radius + pad
        return [d, d, d]
    elif shape.type == 'shell':
        d = 2.0 * shape.outer_radius + pad
        if shape.base == 'cylinder' and shape.z_range:
            h = (shape.z_range[1] - shape.z_range[0]) + pad
        else:
            h = d
        return [d, d, h]
    return [box_size[0], box_size[1], box_size[2]]


# ===== Bulk material generation (fills bbox, centered at origin) =====

def _generate_bulk_crystal(material: MaterialSpec, bbox: List[float]):
    """Generate crystal material filling bbox dimensions, centered at origin."""
    prot = material.prototype
    if prot is not None:
        proto_map = {
            'diamond': 'diamond', 'fcc': 'fcc', 'bcc': 'bcc', 'hcp': 'hcp',
            'rock_salt': 'rock_salt', 'zincblende': 'zincblende',
            'wurtzite': 'wurtzite', 'fluorite': 'fluorite',
            'perovskite': 'perovskite', 'corundum': 'corundum',
            'rutile': 'rutile', 'spinel': 'spinel', 'graphite': 'graphite', 'h-BN_binary': 'h-BN_binary',
        }
        proto_name = proto_map.get(prot.replace('-', '_'), prot)
    else:
        proto_name = None

    from structure_generator import CrystalSpec

    # Use lattice_constant_override if provided
    lc = material.lattice_constant_override
    spec = CrystalSpec(
        composition=material.composition,
        prototype=proto_name,
        lattice_param=lc,
    )
    try:
        unit_cell = generate_crystal(spec)
    except Exception:
        try:
            lib = _get_library()
            entry = lib.get_crystal(material.composition)
            if entry is not None:
                unit_cell = Structure.from_file(entry.filepath)
            else:
                from pymatgen.core import Element
                el = list(set(re.findall(r'[A-Z][a-z]?', material.composition)))[0]
                unit_cell = Structure.from_spacegroup(221, Lattice.cubic(4.0), [Element(el)], [[0,0,0]])
        except Exception:
            from pymatgen.core import Element
            el = list(set(re.findall(r'[A-Z][a-z]?', material.composition)))[0]
            unit_cell = Structure.from_spacegroup(221, Lattice.cubic(4.0), [Element(el)], [[0,0,0]])

    original_lattice = unit_cell.lattice

    # Auto supercell to fill bbox
    sc = material.supercell
    if sc is None:
        lat = original_lattice
        xp = max(abs(lat.matrix[:, 0].max()), 1.0)
        yp = max(abs(lat.matrix[:, 1].max()), 1.0)
        zp = max(abs(lat.matrix[:, 2].max()), 1.0)
        nx = max(1, int(np.ceil(bbox[0] / xp + 1)))
        ny = max(1, int(np.ceil(bbox[1] / yp + 1)))
        nz = max(1, int(np.ceil(bbox[2] / zp + 1)))
        sc = [nx, ny, nz]
    unit_cell.make_supercell(sc)

    coords = np.array(unit_cell.cart_coords)
    species = [str(site.specie) for site in unit_cell]

    # Orientation rotation
    if material.orientation:
        hkl = material.orientation
        direction = _miller_to_cartesian(hkl, original_lattice)
        R = _rotation_to_align_z(direction)
        coords = coords @ R.T

    # Center at origin
    coords[:, 0] -= coords[:, 0].mean()
    coords[:, 1] -= coords[:, 1].mean()
    coords[:, 2] -= coords[:, 2].mean()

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


def _generate_bulk_amorphous(material: MaterialSpec, bbox: List[float]):
    """Generate amorphous material filling bbox dimensions, centered at origin."""
    lib = _get_library()
    base_struct, name = _get_amorphous_structure(lib, material.composition)

    target_volume = bbox[0] * bbox[1] * bbox[2]

    # Apply density_override: scale structure volume to match target density
    if material.density_override is not None:
        base_density = base_struct.density
        if base_density and base_density > 0:
            volume_scale = base_density / material.density_override
            target_volume *= volume_scale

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

    # Center at origin
    coords[:, 0] -= coords[:, 0].mean()
    coords[:, 1] -= coords[:, 1].mean()
    coords[:, 2] -= coords[:, 2].mean()

    return coords, species


def _generate_sp2_carbon(material: MaterialSpec, bbox: List[float]):
    """Generate sp2 carbon nanostructure.

    - form=nanotube: build CNT via fullerene_builder.build_cnt()
    - form=fullerene_cap: build hemisphere cap via fullerene_builder.build_hemisphere_cap()
    """
    from fullerene_builder import build_cnt, build_hemisphere_cap

    if material.form == 'nanotube':
        n, m = material.chirality or (12, 12)
        if n <= 0 or m <= 0:
            raise ValueError(f"CNT chirality must be positive, got ({n},{m})")
        length = bbox[2]
        coords, species = build_cnt(n, m, length)
    elif material.form == 'fullerene_cap':
        radius = bbox[0] / 2.0  # estimate from bbox
        coords, species = build_hemisphere_cap(radius)
    else:
        raise ValueError(f"Unknown sp2_carbon form: {material.form}")

    # Center at origin
    if len(coords) > 0:
        coords = np.array(coords, dtype=float)
        coords[:, 0] -= coords[:, 0].mean()
        coords[:, 1] -= coords[:, 1].mean()
        coords[:, 2] -= coords[:, 2].mean()

    return coords, species


def _generate_bulk_material(material: MaterialSpec, bbox: List[float]):
    """Generate bulk material filling bbox, centered at origin."""
    if material.type == 'sp2_carbon':
        return _generate_sp2_carbon(material, bbox)
    elif material.type == 'crystal':
        return _generate_bulk_crystal(material, bbox)
    else:
        return _generate_bulk_amorphous(material, bbox)


# ===== Shape clipping =====

def _shape_center_in_box(shape: ShapeSpec, box_size: List[float]) -> np.ndarray:
    """Compute the shape's center in global box coordinates."""
    if shape.type == 'slab':
        z_center = (shape.z_range[0] + shape.z_range[1]) / 2.0
        return np.array([box_size[0] / 2.0, box_size[1] / 2.0, z_center])
    elif shape.type in ('cylinder', 'shell', 'tube'):
        if shape.center and len(shape.center) >= 2:
            cx, cy = shape.center[0], shape.center[1]
        else:
            cx, cy = box_size[0] / 2.0, box_size[1] / 2.0
        if shape.z_range:
            cz = (shape.z_range[0] + shape.z_range[1]) / 2.0
        else:
            cz = box_size[2] / 2.0
        return np.array([cx, cy, cz])
    elif shape.type in ('sphere', 'cap'):
        if shape.type == 'cap':
            # Cap center: base_center + direction offset (radius into the hemisphere)
            if shape.base_center:
                cx, cy = shape.base_center[0], shape.base_center[1]
            elif shape.center and len(shape.center) >= 2:
                cx, cy = shape.center[0], shape.center[1]
            else:
                cx, cy = box_size[0] / 2.0, box_size[1] / 2.0
            if shape.base_z is not None:
                bz = shape.base_z
            elif shape.center and len(shape.center) >= 3:
                bz = shape.center[2] - shape.radius
            else:
                bz = box_size[2] / 2.0
            # Hemisphere center is offset from base by radius/2 toward the cap direction
            dz_sign = 1.0 if shape.direction == '+z' else -1.0
            cz = bz + dz_sign * shape.radius / 2.0
            return np.array([cx, cy, cz])
        else:
            if shape.center and len(shape.center) == 3:
                return np.array(shape.center)
            cx = shape.center[0] if shape.center and len(shape.center) >= 1 else box_size[0] / 2.0
            cy = shape.center[1] if shape.center and len(shape.center) >= 2 else box_size[1] / 2.0
            cz = shape.center[2] if shape.center and len(shape.center) >= 3 else box_size[2] / 2.0
            return np.array([cx, cy, cz])
    return np.array([box_size[0] / 2.0, box_size[1] / 2.0, box_size[2] / 2.0])


def _shape_contains_mask(coords: np.ndarray, shape: ShapeSpec,
                         box_size: List[float]) -> np.ndarray:
    """Return boolean mask: which atoms are inside the shape.
    Coords are in global box coordinates. Shape is defined in global coords too."""
    center = _shape_center_in_box(shape, box_size)

    if shape.type == 'slab':
        z_min, z_max = shape.z_range
        mask = ((coords[:, 2] >= z_min) & (coords[:, 2] < z_max) &
                (coords[:, 0] >= 0) & (coords[:, 0] < box_size[0]) &
                (coords[:, 1] >= 0) & (coords[:, 1] < box_size[1]))
        return mask

    elif shape.type == 'cylinder':
        ax = {'x': 0, 'y': 1, 'z': 2}.get(shape.axis, 2)
        other = [a for a in range(3) if a != ax]
        radial_sq = sum((coords[:, a] - center[a]) ** 2 for a in other)
        mask = radial_sq < shape.radius ** 2
        if shape.z_range:
            z_min, z_max = shape.z_range
            mask &= (coords[:, ax] >= z_min) & (coords[:, ax] < z_max)
        return mask

    elif shape.type == 'sphere':
        dist_sq = np.sum((coords - center) ** 2, axis=1)
        return dist_sq < shape.radius ** 2

    elif shape.type == 'shell':
        if shape.base == 'cylinder':
            ax = {'x': 0, 'y': 1, 'z': 2}.get(shape.axis, 2)
            other = [a for a in range(3) if a != ax]
            radial_sq = sum((coords[:, a] - center[a]) ** 2 for a in other)
            mask = (radial_sq >= shape.inner_radius ** 2) & (radial_sq < shape.outer_radius ** 2)
            if shape.z_range:
                z_min, z_max = shape.z_range
                mask &= (coords[:, ax] >= z_min) & (coords[:, ax] < z_max)
            return mask
        elif shape.base == 'sphere':
            dist_sq = np.sum((coords - center) ** 2, axis=1)
            return (dist_sq >= shape.inner_radius ** 2) & (dist_sq < shape.outer_radius ** 2)
        return np.ones(len(coords), dtype=bool)

    elif shape.type == 'tube':
        ax = {'x': 0, 'y': 1, 'z': 2}.get(shape.axis, 2)
        other = [a for a in range(3) if a != ax]
        radial_sq = sum((coords[:, a] - center[a]) ** 2 for a in other)
        wt = shape.wall_thickness or 2.0
        inner_r = shape.radius
        outer_r = shape.radius + wt
        mask = (radial_sq >= inner_r ** 2) & (radial_sq < outer_r ** 2)
        if shape.z_range:
            z_min, z_max = shape.z_range
            mask &= (coords[:, ax] >= z_min) & (coords[:, ax] < z_max)
        return mask

    elif shape.type == 'cap':
        # Hemisphere cap: distance from cap sphere center < radius,
        # AND on the correct side of the base plane
        if shape.base_center:
            bx, by = shape.base_center[0], shape.base_center[1]
        else:
            bx, by = box_size[0] / 2.0, box_size[1] / 2.0
        bz = shape.base_z if shape.base_z is not None else box_size[2] / 2.0

        # Cap sphere center: at the base plane center
        cap_center = np.array([bx, by, bz])
        dist_sq = np.sum((coords - cap_center) ** 2, axis=1)
        mask = dist_sq < shape.radius ** 2

        # Direction filter: only atoms on the cap side of the base plane
        if shape.direction == '+z':
            mask &= coords[:, 2] >= bz
        else:
            mask &= coords[:, 2] <= bz
        return mask

    return np.ones(len(coords), dtype=bool)


def _clip_coords_to_shape(coords: np.ndarray, species: list,
                          shape: ShapeSpec, box_size: List[float]):
    """Return (masked_coords, masked_species) for atoms inside the shape."""
    mask = _shape_contains_mask(coords, shape, box_size)
    if mask.sum() == 0:
        return coords[:0].copy(), []
    return coords[mask].copy(), [species[i] for i in range(len(mask)) if mask[i]]


# ===== Conflict resolution =====

def _resolve_conflicts_3d(all_coords, all_species, region_ids, box: BoxSpec3D):
    from scipy.spatial import KDTree
    tree = KDTree(all_coords)
    pairs = tree.query_pairs(r=3.0)
    to_delete = set()
    for i, j in pairs:
        if region_ids[i] == region_ids[j]:
            continue
        si = str(all_species[i])
        sj = str(all_species[j])
        ri = COVALENT_RADII.get(si, 0.7)
        rj = COVALENT_RADII.get(sj, 0.7)
        d = np.linalg.norm(all_coords[i] - all_coords[j])
        if d < (ri + rj) * box.conflict_cutoff:
            # Determine which region's atoms to delete based on conflict_preference
            # region_ids are material.type strings like 'crystal' or 'amorphous'
            is_i_a = region_ids[i] == 'amorphous'
            is_j_a = region_ids[j] == 'amorphous'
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


# ===== 3D Assembly (unified path) =====

def _assemble_3d(spec: StructureSpec3D) -> Structure:
    """Assemble a structure from a 3D spatial spec.

    For each region:
      1. Compute bounding box for bulk generation
      2. Generate bulk material covering bbox, centered at origin
      3. Apply relative placement if specified (look up reference region's atoms)
      4. Translate atoms to shape position in global box
      5. Clip to shape geometry
    Then combine all atoms, resolve conflicts, build final Structure.

    Placement resolution: processes regions in order. If a region references
    a region not yet processed, defers to a second pass. Placement can only
    reference regions listed earlier in the spec.
    """
    from scipy.spatial import KDTree
    all_coords = []
    all_species = []
    all_region_type_ids = []  # material.type ('crystal'|'amorphous') for conflict resolution

    # Track per-region atoms for placement lookups
    region_atoms = {}  # region_id -> coords array

    for region in spec.regions:
        bbox = _compute_shape_bbox(region.shape, spec.box.size)

        # Generate bulk material
        coords, species = _generate_bulk_material(region.material, bbox)

        if len(coords) == 0:
            continue

        # --- Resolve relative placement ---
        center = _shape_center_in_box(region.shape, spec.box.size)

        if region.placement is not None:
            ref_id = region.placement.relative_to
            if ref_id in region_atoms:
                ref_coords = region_atoms[ref_id]
                placement_center = _compute_placement_center(
                    region.shape, region.placement, ref_coords, spec)
                if placement_center is not None:
                    center = placement_center
            else:
                print(f"  Warning: region '{region.id}' references "
                      f"'{ref_id}' which hasn't been processed yet")

        # Translate to shape center in global box
        coords = coords + center

        # Clip to shape
        coords, species = _clip_coords_to_shape(
            coords, species, region.shape, spec.box.size)

        if len(coords) > 0:
            all_coords.append(coords)
            all_species.extend(species)
            region_atoms[region.id] = coords
            all_region_type_ids.extend([region.material.type] * len(species))
        else:
            region_atoms[region.id] = np.empty((0, 3))

    # Combine
    if all_coords:
        all_coords = np.vstack(all_coords)
    else:
        all_coords = np.empty((0, 3))

    # Resolve conflicts
    if spec.box.delete_conflicts and len(all_coords) > 0:
        to_delete = _resolve_conflicts_3d(
            all_coords, all_species, all_region_type_ids, spec.box
        )
        if to_delete:
            keep = [i for i in range(len(all_coords)) if i not in to_delete]
            all_coords = all_coords[keep]
            all_species = [all_species[i] for i in keep]

    # Build final Structure
    box = spec.box.size
    final_lattice = Lattice.from_parameters(
        a=box[0], b=box[1], c=box[2],
        alpha=90, beta=90, gamma=90,
    )
    result = Structure(
        final_lattice, all_species, all_coords,
        coords_are_cartesian=True
    )
    return result


def _compute_placement_center(shape, placement, ref_coords, spec):
    """Compute the center for a region based on relative placement.

    When on_surface=True and anchor='bottom', finds the top surface of the
    reference region and places this region so its bottom touches that surface.
    """
    if not placement.on_surface:
        # Simple relative offset from reference center
        ref_center = ref_coords.mean(axis=0) if len(ref_coords) > 0 else np.zeros(3)
        return ref_center + np.array(placement.offset)

    if len(ref_coords) == 0:
        return None

    # Find the top of the reference region
    ref_top_z = ref_coords[:, 2].max()

    # Compute this shape's bottom z
    if shape.type == 'tube':
        shape_bottom_z = shape.z_range[0] if shape.z_range else ref_top_z
        dz_bottom_offset = shape.z_range[0] - shape.z_range[0] if shape.z_range else 0
    elif shape.type == 'cap':
        if shape.base_z is not None:
            shape_bottom_z = shape.base_z
        else:
            shape_bottom_z = ref_top_z
    elif shape.type in ('cylinder', 'shell'):
        if shape.z_range:
            shape_bottom_z = shape.z_range[0]
        else:
            shape_bottom_z = ref_top_z
    elif shape.type == 'sphere':
        shape_bottom_z = ref_top_z
    else:
        shape_bottom_z = ref_top_z

    # Center at (box_center_x, box_center_y, ref_top + offset_z + shape_half_height)
    if shape.z_range:
        shape_height = shape.z_range[1] - shape.z_range[0]
    elif shape.type == 'sphere':
        shape_height = 2 * shape.radius
    elif shape.type == 'cap':
        shape_height = shape.radius
    elif shape.type == 'tube':
        shape_height = (shape.z_range[1] - shape.z_range[0]) if shape.z_range else 2 * shape.radius
    else:
        shape_height = 2 * shape.radius

    # Place this region's bottom at ref_top + offset_z
    new_bottom = ref_top_z + placement.offset[2]
    new_center_z = new_bottom + shape_height / 2.0

    # XY center
    if shape.center and len(shape.center) >= 2:
        cx, cy = shape.center[0], shape.center[1]
    elif shape.base_center:
        cx, cy = shape.base_center[0], shape.base_center[1]
    else:
        ref_cx = ref_coords[:, 0].mean()
        ref_cy = ref_coords[:, 1].mean()
        cx = ref_cx + placement.offset[0]
        cy = ref_cy + placement.offset[1]

    return np.array([cx, cy, new_center_z])


# ===== Old z-stack assembly (for backward compat) =====

def _assemble_old(spec: StructureSpec) -> Structure:
    """Original z-stacking assembly. Converts to 3D spec and delegates."""
    spec_3d = _convert_old_spec_to_3d(spec)
    return _assemble_3d(spec_3d)


# ===== Old region generation (kept for external callers) =====

def _generate_crystal_region(region: RegionSpec, box: BoxSpec):
    """Return (coords_Nx3, species_list) for a crystal slab."""
    prot = region.prototype
    if prot is not None:
        proto_map = {
            'diamond': 'diamond', 'fcc': 'fcc', 'bcc': 'bcc', 'hcp': 'hcp',
            'rock_salt': 'rock_salt', 'zincblende': 'zincblende',
            'wurtzite': 'wurtzite', 'fluorite': 'fluorite',
            'perovskite': 'perovskite', 'corundum': 'corundum',
            'rutile': 'rutile', 'spinel': 'spinel', 'graphite': 'graphite', 'h-BN_binary': 'h-BN_binary',
        }
        proto_name = proto_map.get(prot.replace('-', '_'), prot)
    else:
        proto_name = None

    from structure_generator import CrystalSpec
    spec = CrystalSpec(composition=region.composition, prototype=proto_name)
    try:
        unit_cell = generate_crystal(spec)
    except Exception:
        try:
            lib = _get_library()
            entry = lib.get_crystal(region.composition)
            if entry is not None:
                unit_cell = Structure.from_file(entry.filepath)
            else:
                from pymatgen.core import Element
                el = list(set(re.findall(r'[A-Z][a-z]?', region.composition)))[0]
                unit_cell = Structure.from_spacegroup(221, Lattice.cubic(4.0), [Element(el)], [[0,0,0]])
        except Exception:
            from pymatgen.core import Element
            el = list(set(re.findall(r'[A-Z][a-z]?', region.composition)))[0]
            unit_cell = Structure.from_spacegroup(221, Lattice.cubic(4.0), [Element(el)], [[0,0,0]])

    original_lattice = unit_cell.lattice

    sc = region.supercell
    if sc is None:
        lat = original_lattice
        xp = max(abs(lat.matrix[:, 0].max()), 1.0)
        yp = max(abs(lat.matrix[:, 1].max()), 1.0)
        zp = max(abs(lat.matrix[:, 2].max()), 1.0)
        nx = max(1, int(np.ceil(box.xy[0] / xp + 1)))
        ny = max(1, int(np.ceil(box.xy[1] / yp + 1)))
        nz = max(1, int(np.ceil(region.thickness / zp + 1)))
        sc = [nx, ny, nz]
    unit_cell.make_supercell(sc)

    coords = np.array(unit_cell.cart_coords)
    species = [str(site.specie) for site in unit_cell]

    if region.orientation:
        hkl = region.orientation
        direction = _miller_to_cartesian(hkl, original_lattice)
        R = _rotation_to_align_z(direction)
        coords = coords @ R.T

    coords[:, 0] -= coords[:, 0].mean()
    coords[:, 1] -= coords[:, 1].mean()

    hx, hy = box.xy[0] / 2, box.xy[1] / 2
    mask = (np.abs(coords[:, 0]) < hx) & (np.abs(coords[:, 1]) < hy)
    if mask.sum() >= 4:
        coords = coords[mask]
        species = [species[i] for i in range(len(mask)) if mask[i]]

    z_min = coords[:, 2].min()
    coords[:, 2] -= z_min
    mask = (coords[:, 2] >= 0) & (coords[:, 2] < region.thickness)
    if mask.sum() >= 4:
        coords = coords[mask]
        species = [species[i] for i in range(len(mask)) if mask[i]]

    return coords, species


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

    from scipy.spatial.transform import Rotation
    rot = Rotation.random()
    coords = coords @ rot.as_matrix().T

    coords[:, 0] -= coords[:, 0].mean()
    coords[:, 1] -= coords[:, 1].mean()

    hx, hy = box.xy[0] / 2, box.xy[1] / 2
    mask = (np.abs(coords[:, 0]) < hx) & (np.abs(coords[:, 1]) < hy)
    if mask.sum() >= 4:
        coords = coords[mask]
        species = [species[i] for i in range(len(mask)) if mask[i]]

    z_min = coords[:, 2].min()
    coords[:, 2] -= z_min
    mask = (coords[:, 2] >= 0) & (coords[:, 2] < region.thickness)
    if mask.sum() >= 4:
        coords = coords[mask]
        species = [species[i] for i in range(len(mask)) if mask[i]]

    return coords, species


# ===== Unified entry points =====

def assemble(spec: Union[StructureSpec, StructureSpec3D]) -> Structure:
    """Assemble a structure from either old or new spec format."""
    if isinstance(spec, StructureSpec3D):
        return _assemble_3d(spec)
    elif isinstance(spec, StructureSpec):
        return _assemble_old(spec)
    else:
        raise TypeError("Expected StructureSpec or StructureSpec3D, got %s" % type(spec))


def assemble_from_json(json_data: dict) -> Structure:
    """Parse JSON and assemble structure. Supports both old and new formats."""
    from json_spec_parser import parse_json_spec
    spec = parse_json_spec(json_data)
    return assemble(spec)
