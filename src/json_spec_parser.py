"""
json_spec_parser.py — Parse and validate the JSON structure generation spec.

Supports two formats:
  OLD (z-stacking): box.xy, box.vacuum, region.thickness, region.gap_above
  NEW (3D spatial):   box.size, region.shape + region.material

Old format is auto-converted to the new 3D model internally.
"""

import re
from dataclasses import dataclass, field
from typing import Optional, List, Union


# ===== New 3D schema dataclasses =====

@dataclass
class ShapeSpec:
    """A 3D geometric region in the global box coordinate frame (origin at 0,0,0)."""
    type: str  # 'slab' | 'cylinder' | 'sphere' | 'shell' | 'tube' | 'cap'

    # Slab
    z_range: Optional[List[float]] = None  # [z_min, z_max]

    # Cylinder / Sphere / Tube
    center: Optional[List[float]] = None   # [x, y] or [x, y, z]; defaults to box center
    radius: Optional[float] = None
    axis: str = 'z'                         # 'x' | 'y' | 'z' for cylinder/tube

    # Shell
    base: Optional[str] = None              # 'cylinder' | 'sphere'
    inner_radius: Optional[float] = None
    outer_radius: Optional[float] = None

    # Tube (hollow cylindrical shell, interior is vacuum)
    wall_thickness: Optional[float] = None  # radial thickness; default from CNT geometry

    # Cap (hemisphere matching a tube)
    base_center: Optional[List[float]] = None  # [x, y] of circular base
    base_z: Optional[float] = None              # z of base plane
    direction: str = '+z'                       # '+z' | '-z': which way the cap extends
    chirality: Optional[List[int]] = None       # [n, m] for CNT junction matching


@dataclass
class MaterialSpec:
    """Material filling a shape."""
    type: str  # 'crystal' | 'amorphous' | 'sp2_carbon'
    composition: str

    # Crystal
    prototype: Optional[str] = None
    supercell: Optional[List[int]] = None
    orientation: Optional[List[int]] = None
    lattice_constant_override: Optional[float] = None

    # Amorphous
    source: str = 'library'
    density_override: Optional[float] = None

    # sp2_carbon
    form: Optional[str] = None           # 'nanotube' | 'fullerene_cap'
    chirality: Optional[List[int]] = None  # [n, m] for nanotube chirality


@dataclass
class PlacementSpec:
    """Relative placement: position a region relative to another region."""
    relative_to: str                       # region ID to position relative to
    anchor: str = 'bottom'                 # 'bottom' | 'top' | 'center' of this region
    on_surface: bool = True                # place on the surface of the reference region
    offset: List[float] = field(default_factory=lambda: [0.0, 0.0, 0.0])  # Å


@dataclass
class RegionSpec3D:
    """One spatial region = shape + material + optional relative placement."""
    id: str
    shape: ShapeSpec
    material: MaterialSpec
    placement: Optional[PlacementSpec] = None


@dataclass
class BoxSpec3D:
    """Global box defined by explicit 3D size."""
    size: List[float] = field(default_factory=lambda: [30.0, 30.0, 60.0])
    delete_conflicts: bool = True
    conflict_cutoff: float = 0.6
    conflict_preference: str = 'amorphous'


@dataclass
class StructureSpec3D:
    """Complete 3D structure generation specification."""
    name: str
    description: str = ''
    box: BoxSpec3D = field(default_factory=BoxSpec3D)
    regions: List[RegionSpec3D] = field(default_factory=list)


# ===== Old schema dataclasses (kept for backward compat) =====

@dataclass
class RegionSpec:
    """Normalized specification for one material region (old z-stack format)."""
    id: str
    type: str              # "crystal" or "amorphous"
    composition: str        # e.g. "Si", "SiO2", "TiN"
    thickness: float        # z extent in Angstroms
    gap_above: float = 0.0  # gap to next region above
    prototype: Optional[str] = None
    supercell: Optional[List[int]] = None
    orientation: Optional[List[int]] = None
    source: str = "library"
    density_override: Optional[float] = None


@dataclass
class BoxSpec:
    """Global box parameters (old format)."""
    xy: List[float] = field(default_factory=lambda: [15.0, 15.0])
    vacuum: float = 15.0
    delete_conflicts: bool = True
    conflict_cutoff: float = 0.6
    conflict_preference: str = "amorphous"


@dataclass
class StructureSpec:
    """Complete structure generation specification (old format)."""
    name: str
    description: str = ""
    box: BoxSpec = field(default_factory=BoxSpec)
    regions: List[RegionSpec] = field(default_factory=list)


# ===== Lattice constant lookup =====

PROTOTYPE_LATTICE = {
    'diamond':    {'Si': 5.43, 'Ge': 5.66, 'C': 3.57},
    'fcc':        {'Cu': 3.61, 'Au': 4.08, 'Ag': 4.09, 'Al': 4.05,
                   'Ni': 3.52, 'Pt': 3.92, 'Pd': 3.89},
    'bcc':        {'W': 3.16, 'Fe': 2.87, 'Cr': 2.88, 'Mo': 3.15},
    'hcp':        {'Co': 2.51, 'Ti': 2.95},
    'rock_salt':  {'TiN': 4.24, 'TaN': 4.39, 'MgO': 4.21, 'CaO': 4.81, 'WN': 4.13},
    'zincblende': {'GaAs': 5.65, 'GaP': 5.45, 'InP': 5.87, 'SiC': 4.36, 'ZnS': 5.41},
    'wurtzite':   {'GaN': 3.19, 'AlN': 3.11, 'ZnO': 3.25},
    'fluorite':   {'CaF2': 5.46, 'HfO2': 5.12, 'ZrO2': 5.15, 'CeO2': 5.41},
    'perovskite': {'BaTiO3': 4.01, 'SrTiO3': 3.90},
    'corundum':   {'Al2O3': 4.76, 'Fe2O3': 5.04},
    'rutile':     {'TiO2': 4.59, 'SnO2': 4.74},
    'spinel':     {'MgAl2O4': 8.08},
    'graphite':   {'C': 2.46, 'BN': 2.50},
}


def get_lattice_constant(prototype: str, composition: str) -> float:
    """Get approximate lattice constant for a crystal."""
    comp_map = PROTOTYPE_LATTICE.get(prototype, {})
    if composition in comp_map:
        return comp_map[composition]
    elem = re.match(r'([A-Z][a-z]?)', composition)
    if elem:
        for comp, a in comp_map.items():
            if comp.startswith(elem.group(1)):
                return a
    return 4.0


# ===== New format parser =====

def parse_json_spec_3d(data: dict) -> StructureSpec3D:
    """Parse new-format JSON (shape-based regions)."""

    # --- Box ---
    box_data = data.get('box', {})
    box = BoxSpec3D(
        size=box_data.get('size', [30.0, 30.0, 60.0]),
        delete_conflicts=box_data.get('delete_conflicts', True),
        conflict_cutoff=box_data.get('conflict_cutoff', 0.6),
        conflict_preference=box_data.get('conflict_preference', 'amorphous'),
    )

    # --- Regions ---
    regions = []
    for i, r in enumerate(data.get('regions', [])):
        # Parse shape
        shape_data = r.get('shape', {})
        shape_type = shape_data.get('type', 'slab')
        if shape_type not in ('slab', 'cylinder', 'sphere', 'shell', 'tube', 'cap'):
            raise ValueError(f"Region {i}: unknown shape type '{shape_type}'")

        shape = ShapeSpec(type=shape_type)

        if shape_type == 'slab':
            zr = shape_data.get('z_range')
            if zr is None or len(zr) != 2:
                raise ValueError(f"Region {i}: slab requires z_range [z_min, z_max]")
            shape.z_range = [float(zr[0]), float(zr[1])]

        elif shape_type == 'cylinder':
            shape.center = [float(c) for c in shape_data.get('center', [])] or None
            shape.radius = float(shape_data.get('radius', 5.0))
            shape.axis = shape_data.get('axis', 'z')
            zr = shape_data.get('z_range')
            if zr:
                shape.z_range = [float(zr[0]), float(zr[1])]

        elif shape_type == 'sphere':
            shape.center = [float(c) for c in shape_data.get('center', [])] or None
            shape.radius = float(shape_data.get('radius', 5.0))

        elif shape_type == 'shell':
            shape.base = shape_data.get('base', 'cylinder')
            if shape.base not in ('cylinder', 'sphere'):
                raise ValueError(f"Region {i}: shell base must be 'cylinder' or 'sphere'")
            shape.center = [float(c) for c in shape_data.get('center', [])] or None
            shape.inner_radius = float(shape_data.get('inner_radius', 0))
            shape.outer_radius = float(shape_data.get('outer_radius', 0))
            if shape.inner_radius >= shape.outer_radius:
                raise ValueError(f"Region {i}: shell inner_radius must be < outer_radius")
            shape.axis = shape_data.get('axis', 'z')
            zr = shape_data.get('z_range')
            if zr:
                shape.z_range = [float(zr[0]), float(zr[1])]

        elif shape_type == 'tube':
            shape.center = [float(c) for c in shape_data.get('center', [])] or None
            shape.radius = float(shape_data.get('radius', 5.0))
            shape.axis = shape_data.get('axis', 'z')
            shape.wall_thickness = float(shape_data.get('wall_thickness', 0))
            zr = shape_data.get('z_range')
            if zr:
                shape.z_range = [float(zr[0]), float(zr[1])]

        elif shape_type == 'cap':
            bc = shape_data.get('base_center')
            if bc:
                shape.base_center = [float(x) for x in bc]
            shape.base_z = float(shape_data.get('base_z', 0)) if 'base_z' in shape_data else None
            shape.radius = float(shape_data.get('radius', 5.0))
            shape.direction = shape_data.get('direction', '+z')
            ch = shape_data.get('chirality')
            if ch:
                shape.chirality = [int(x) for x in ch]

        # Parse material
        mat_data = r.get('material', {})
        mat_type = mat_data.get('type', 'crystal')
        if mat_type not in ('crystal', 'amorphous', 'sp2_carbon'):
            raise ValueError(f"Region {i}: unknown material type '{mat_type}'")

        material = MaterialSpec(
            type=mat_type,
            composition=mat_data.get('composition', ''),
        )
        if not material.composition:
            raise ValueError(f"Region {i}: composition is required")

        if mat_type == 'crystal':
            material.prototype = mat_data.get('prototype')
            sc = mat_data.get('supercell')
            material.supercell = [int(x) for x in sc] if sc else None
            ori = mat_data.get('orientation')
            material.orientation = [int(x) for x in ori] if ori else None
            lc = mat_data.get('lattice_constant_override')
            material.lattice_constant_override = float(lc) if lc is not None else None

        if mat_type == 'amorphous':
            material.source = mat_data.get('source', 'library')
            d = mat_data.get('density_override')
            material.density_override = float(d) if d is not None else None

        if mat_type == 'sp2_carbon':
            material.form = mat_data.get('form', 'nanotube')
            if material.form not in ('nanotube', 'fullerene_cap'):
                raise ValueError(f"Region {i}: sp2_carbon form must be 'nanotube' or 'fullerene_cap'")
            ch = mat_data.get('chirality')
            if ch:
                material.chirality = [int(x) for x in ch]

        # Parse placement (optional relative positioning)
        placement = None
        place_data = r.get('placement')
        if place_data:
            placement = PlacementSpec(
                relative_to=place_data.get('relative_to', ''),
                anchor=place_data.get('anchor', 'bottom'),
                on_surface=place_data.get('on_surface', True),
                offset=[float(x) for x in place_data.get('offset', [0.0, 0.0, 0.0])],
            )

        regions.append(RegionSpec3D(
            id=r.get('id', f'region_{i}'),
            shape=shape,
            material=material,
            placement=placement,
        ))

    if not regions:
        raise ValueError("At least one region is required")

    return StructureSpec3D(
        name=data.get('name', 'generated'),
        description=data.get('description', ''),
        box=box,
        regions=regions,
    )


# ===== Old format parser =====

def _parse_json_spec_old(data: dict) -> StructureSpec:
    """Parse old-format JSON (z-stacking)."""

    box_data = data.get('box', {})
    box = BoxSpec(
        xy=box_data.get('xy', [15.0, 15.0]),
        vacuum=box_data.get('vacuum', 15.0),
        delete_conflicts=box_data.get('delete_conflicts', True),
        conflict_cutoff=box_data.get('conflict_cutoff', 0.6),
        conflict_preference=box_data.get('conflict_preference', 'amorphous'),
    )

    regions = []
    for i, r in enumerate(data.get('regions', [])):
        rtype = r.get('type', 'crystal')
        if rtype not in ('crystal', 'amorphous'):
            raise ValueError(f"Region {i}: unknown type '{rtype}'")

        rs = RegionSpec(
            id=r.get('id', f'region_{i}'),
            type=rtype,
            composition=r.get('composition', ''),
            thickness=float(r.get('thickness', 15.0)),
            gap_above=float(r.get('gap_above', 0.0)),
        )

        if rtype == 'crystal':
            rs.prototype = r.get('prototype')
            sc = r.get('supercell')
            rs.supercell = [int(x) for x in sc] if sc else None
            ori = r.get('orientation')
            rs.orientation = [int(x) for x in ori] if ori else None

        if rtype == 'amorphous':
            rs.source = r.get('source', 'library')
            d = r.get('density_override')
            rs.density_override = float(d) if d is not None else None

        regions.append(rs)

    if not regions:
        raise ValueError("At least one region is required")

    return StructureSpec(
        name=data.get('name', 'generated'),
        description=data.get('description', ''),
        box=box,
        regions=regions,
    )


# ===== Format detection and auto-conversion =====

def _is_new_format(data: dict) -> bool:
    """Detect whether JSON uses the new 3D spatial format."""
    box = data.get('box', {})
    if 'size' in box:
        return True
    for r in data.get('regions', []):
        if 'shape' in r or 'material' in r:
            return True
        if 'thickness' not in r:
            return True
    return False


def _convert_old_spec_to_3d(old: StructureSpec) -> StructureSpec3D:
    """Convert old z-stack spec to new 3D spatial spec."""
    total_z = sum(r.thickness for r in old.regions)
    total_z += sum(r.gap_above for r in old.regions)
    total_z += old.box.vacuum

    # Use the old format's explicit xy box dimensions (not the oversized cubic cell)
    # Old code used a cubic container but trimmed atoms to ±box.xy/2 in xy.
    # New slab shape fills the entire cell xy, so cell must match box.xy exactly.
    box_size = [old.box.xy[0], old.box.xy[1], total_z]

    box = BoxSpec3D(
        size=box_size,
        delete_conflicts=old.box.delete_conflicts,
        conflict_cutoff=old.box.conflict_cutoff,
        conflict_preference=old.box.conflict_preference,
    )

    z_offset = 0.0
    regions = []
    for i, region in enumerate(old.regions):
        if i > 0:
            z_offset += old.regions[i - 1].gap_above
        z_min = z_offset
        z_max = z_offset + region.thickness

        regions.append(RegionSpec3D(
            id=region.id,
            shape=ShapeSpec(
                type='slab',
                z_range=[z_min, z_max],
            ),
            material=MaterialSpec(
                type=region.type,
                composition=region.composition,
                prototype=region.prototype,
                supercell=region.supercell,
                orientation=region.orientation,
                source=region.source,
                density_override=region.density_override,
            ),
        ))
        z_offset += region.thickness

    return StructureSpec3D(
        name=old.name,
        description=old.description,
        box=box,
        regions=regions,
    )


# ===== Unified entry point =====

def parse_json_spec(data: dict) -> Union[StructureSpec, StructureSpec3D]:
    """Parse JSON spec, auto-detecting old vs new format."""
    if _is_new_format(data):
        return parse_json_spec_3d(data)
    else:
        return _parse_json_spec_old(data)
