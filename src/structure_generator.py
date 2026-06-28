"""
structure_generator.py - Generate atomic structures from specifications.

Provides a unified interface for creating structures:
- Crystal structures: from known prototypes + lattice parameters
- Amorphous structures: retrieved from the structure library
- Heterojunctions: built from two component structures
- Nanostructures: generated with specific shapes (sphere, cylinder, slab, shells)

No GNN or generative model required. Crystal generation uses pymatgen's
Structure.from_spacegroup() with a prototype database. Amorphous structures
come from the library. Complex structures are assembled from these primitives.
"""

import numpy as np
from dataclasses import dataclass, field
from typing import Optional, Union
from pathlib import Path
from pymatgen.core import Structure, Lattice, Element
from structure_library import StructureLibrary


# ===== Prototype database =====
# Maps prototype_name -> dict with spacegroup, wyckoff positions, and
# default lattice parameter ratios.
# This lets us generate any common crystal structure from composition.

PROTOTYPES = {
    # -- Elements --
    'fcc': {
        'spacegroup': 225,
        'symbol': 'Fm-3m',
        'sites': [{'element': 0, 'position': [0, 0, 0]}],
        'lattice_ratio': [1, 1, 1, 90, 90, 90],  # a=b=c, cubic
        'description': 'Face-centered cubic (Cu-type)',
    },
    'bcc': {
        'spacegroup': 229,
        'symbol': 'Im-3m',
        'sites': [{'element': 0, 'position': [0, 0, 0]}],
        'lattice_ratio': [1, 1, 1, 90, 90, 90],
        'description': 'Body-centered cubic (W-type)',
    },
    'hcp': {
        'spacegroup': 194,
        'symbol': 'P63/mmc',
        'sites': [
            {'element': 0, 'position': [1/3, 2/3, 1/4]},
        ],
        'lattice_ratio': [1, 1, 1.633, 90, 90, 120],  # ideal c/a
        'description': 'Hexagonal close-packed (Mg-type)',
    },
    'diamond': {
        'spacegroup': 227,
        'symbol': 'Fd-3m',
        'sites': [{'element': 0, 'position': [0, 0, 0]}],
        'lattice_ratio': [1, 1, 1, 90, 90, 90],
        'description': 'Diamond cubic (Si-type)',
    },
    'graphite': {
        'spacegroup': 194,
        'symbol': 'P63/mmc',
        'sites': [
            {'element': 0, 'position': [1/3, 2/3, 0]},
            {'element': 0, 'position': [2/3, 1/3, 1/2]},
        ],
        'lattice_ratio': [1, 1, 2.73, 90, 90, 120],
        'description': 'Graphite (C-type)',
    },
    'h-BN_binary': {
        'spacegroup': 194,
        'symbol': 'P63/mmc',
        'sites': [
            {'element': 0, 'position': [1/3, 2/3, 0]},
            {'element': 1, 'position': [2/3, 1/3, 1/2]},
        ],
        'lattice_ratio': [1, 1, 2.73, 90, 90, 120],
        'description': 'Hexagonal BN (graphite-type)',
    },

    # -- Binary compounds --
    'rock_salt': {
        'spacegroup': 225,
        'symbol': 'Fm-3m',
        'sites': [
            {'element': 0, 'position': [0, 0, 0]},
            {'element': 1, 'position': [0.5, 0.5, 0.5]},
        ],
        'lattice_ratio': [1, 1, 1, 90, 90, 90],
        'description': 'Rock salt (NaCl-type)',
    },
    'zincblende': {
        'spacegroup': 216,
        'symbol': 'F-43m',
        'sites': [
            {'element': 0, 'position': [0, 0, 0]},
            {'element': 1, 'position': [0.25, 0.25, 0.25]},
        ],
        'lattice_ratio': [1, 1, 1, 90, 90, 90],
        'description': 'Zincblende (ZnS-type)',
    },
    'wurtzite': {
        'spacegroup': 186,
        'symbol': 'P63mc',
        'sites': [
            {'element': 0, 'position': [1/3, 2/3, 0]},
            {'element': 1, 'position': [1/3, 2/3, 0.375]},
        ],
        'lattice_ratio': [1, 1, 1.633, 90, 90, 120],
        'description': 'Wurtzite (ZnS-type)',
    },
    'fluorite': {
        'spacegroup': 225,
        'symbol': 'Fm-3m',
        'sites': [
            {'element': 0, 'position': [0, 0, 0]},
            {'element': 1, 'position': [0.25, 0.25, 0.25]},
        ],
        'lattice_ratio': [1, 1, 1, 90, 90, 90],
        'description': 'Fluorite (CaF2-type)',
    },
    'cesium_chloride': {
        'spacegroup': 221,
        'symbol': 'Pm-3m',
        'sites': [
            {'element': 0, 'position': [0, 0, 0]},
            {'element': 1, 'position': [0.5, 0.5, 0.5]},
        ],
        'lattice_ratio': [1, 1, 1, 90, 90, 90],
        'description': 'CsCl-type',
    },
    'perovskite': {
        'spacegroup': 221,
        'symbol': 'Pm-3m',
        'sites': [
            {'element': 0, 'position': [0, 0, 0]},       # A-site (1a)
            {'element': 1, 'position': [0.5, 0.5, 0.5]}, # B-site (1b)
            {'element': 2, 'position': [0.5, 0.5, 0]},   # O (3c) - symmetry generates 3 oxygens
        ],
        'lattice_ratio': [1, 1, 1, 90, 90, 90],
        'description': 'Perovskite (BaTiO3-type)',
    },
    'corundum': {
        'spacegroup': 167,
        'symbol': 'R-3c',
        'sites': [
            {'element': 0, 'position': [0, 0, 0.3522]},
            {'element': 1, 'position': [0.306, 0, 0.25]},
        ],
        'lattice_ratio': [1, 1, 2.73, 90, 90, 120],
        'description': 'Corundum (alpha-Al2O3-type)',
    },
    'rutile': {
        'spacegroup': 136,
        'symbol': 'P42/mnm',
        'sites': [
            {'element': 0, 'position': [0, 0, 0]},
            {'element': 1, 'position': [0.305, 0.305, 0]},
        ],
        'lattice_ratio': [1, 1, 0.644, 90, 90, 90],
        'description': 'Rutile (TiO2-type)',
    },
    'spinel': {
        'spacegroup': 227,
        'symbol': 'Fd-3m',
        'sites': [
            {'element': 0, 'position': [0.125, 0.125, 0.125]},  # Mg (8a)
            {'element': 1, 'position': [0.5, 0.5, 0.5]},         # Al (16d)
            {'element': 2, 'position': [0.262, 0.262, 0.262]},   # O (32e)
        ],
        'lattice_ratio': [1, 1, 1, 90, 90, 90],
        'description': 'Spinel (MgAl2O4-type)',
    },
    'baddeleyite': {
        'spacegroup': 14,
        'symbol': 'P21/c',
        'sites': [
            {'element': 0, 'position': [0.275, 0.039, 0.208]},
            {'element': 1, 'position': [0.070, 0.336, 0.344]},
        ],
        'lattice_ratio': [1, 0.521, 0.532, 90, 99.4, 90],
        'description': 'Baddeleyite (monoclinic ZrO2-type)',
    },
}

# 2D sheet prototypes - monolayer structures
# These are built by hand because pymatgen's from_spacegroup doesn't
# handle 2D structures well (they need vacuum in c-axis).
SHEET_PROTOTYPES = {
    'graphene': {
        'composition': 'C',
        'lattice_a': 2.468,  # Å
        'lattice_c': 15.0,   # Å (vacuum)
        'atoms': [
            {'element': 'C', 'position': [1/3, 2/3, 0.5]},
            {'element': 'C', 'position': [2/3, 1/3, 0.5]},
        ],
        'angles': [90, 90, 120],
        'description': 'Graphene monolayer',
    },
    'h-BN': {
        'composition': 'BN',
        'lattice_a': 2.504,  # Å
        'lattice_c': 15.0,
        'atoms': [
            {'element': 'B', 'position': [1/3, 2/3, 0.5]},
            {'element': 'N', 'position': [2/3, 1/3, 0.5]},
        ],
        'angles': [90, 90, 120],
        'description': 'Hexagonal boron nitride monolayer',
    },
    'MoS2': {
        'composition': 'MoS2',
        'lattice_a': 3.160,  # Å
        'lattice_c': 15.0,
        'atoms': [
            {'element': 'Mo', 'position': [1/3, 2/3, 0.5]},
            {'element': 'S',  'position': [1/3, 2/3, 0.5 + 0.079]},  # S top
            {'element': 'S',  'position': [2/3, 1/3, 0.5 - 0.079]},  # S bottom
        ],
        'angles': [90, 90, 120],
        'description': 'MoS2 monolayer (1T or 2H)',
    },
    'WS2': {
        'composition': 'WS2',
        'lattice_a': 3.153,
        'lattice_c': 15.0,
        'atoms': [
            {'element': 'W', 'position': [1/3, 2/3, 0.5]},
            {'element': 'S', 'position': [1/3, 2/3, 0.5 + 0.081]},
            {'element': 'S', 'position': [2/3, 1/3, 0.5 - 0.081]},
        ],
        'angles': [90, 90, 120],
        'description': 'WS2 monolayer',
    },
    'MoSe2': {
        'composition': 'MoSe2',
        'lattice_a': 3.288,
        'lattice_c': 15.0,
        'atoms': [
            {'element': 'Mo', 'position': [1/3, 2/3, 0.5]},
            {'element': 'Se', 'position': [1/3, 2/3, 0.5 + 0.085]},
            {'element': 'Se', 'position': [2/3, 1/3, 0.5 - 0.085]},
        ],
        'angles': [90, 90, 120],
        'description': 'MoSe2 monolayer',
    },
    'black_phosphorus': {
        'composition': 'P',
        'lattice_a': 3.30,   # Å
        'lattice_b': 4.53,
        'lattice_c': 15.0,
        'atoms': [
            {'element': 'P', 'position': [0.088, 0.168, 0.5 + 0.074]},
            {'element': 'P', 'position': [0.912, 0.832, 0.5 - 0.074]},
        ],
        'angles': [90, 90, 90],  # orthorhombic
        'description': 'Black phosphorus monolayer (phosphorene)',
    },
}

# Map composition/name -> 2D prototype
SHEET_COMPOSITION_MAP = {
    'C': 'graphene',
    'graphene': 'graphene',
    'BN': 'h-BN',
    'hBN': 'h-BN',
    'h-BN': 'h-BN',
    'MoS2': 'MoS2',
    'WS2': 'WS2',
    'MoSe2': 'MoSe2',
    'P': 'black_phosphorus',
    'phosphorene': 'black_phosphorus',
}

# Default lattice parameters (Angstrom) for common compositions
DEFAULT_LATTICE_PARAMS = {
    # Elements
    ('Si', 'diamond'): 5.431,
    ('Ge', 'diamond'): 5.658,
    ('C', 'diamond'): 3.567,
    ('Cu', 'fcc'): 3.615,
    ('Au', 'fcc'): 4.078,
    ('Ag', 'fcc'): 4.086,
    ('Al', 'fcc'): 4.050,
    ('Ni', 'fcc'): 3.524,
    ('Pt', 'fcc'): 3.924,
    ('W', 'bcc'): 3.165,
    ('Fe', 'bcc'): 2.870,
    ('Cr', 'bcc'): 2.884,
    ('Mo', 'bcc'): 3.147,
    ('Co', 'hcp'): 2.507,
    ('Ti', 'hcp'): 2.951,
    # Binary
    ('NaCl', 'rock_salt'): 5.640,
    ('TiN', 'rock_salt'): 4.240,
    ('TaN', 'rock_salt'): 4.330,
    ('MgO', 'rock_salt'): 4.212,
    ('GaAs', 'zincblende'): 5.653,
    ('GaP', 'zincblende'): 5.451,
    ('InP', 'zincblende'): 5.869,
    ('SiC', 'zincblende'): 4.359,
    ('GaN', 'wurtzite'): 3.189,
    ('AlN', 'wurtzite'): 3.111,
    ('ZnO', 'wurtzite'): 3.250,
    ('CaF2', 'fluorite'): 5.463,
    ('HfO2', 'fluorite'): 5.080,
    ('ZrO2', 'fluorite'): 5.090,
    ('CeO2', 'fluorite'): 5.411,
    ('BaTiO3', 'perovskite'): 4.036,
    ('SrTiO3', 'perovskite'): 3.905,
    ('Al2O3', 'corundum'): 4.759,
    ('TiO2', 'rutile'): 4.594,
    ('SnO2', 'rutile'): 4.737,
    ('MgAl2O4', 'spinel'): 8.080,
    ('HfO2', 'baddeleyite'): 5.116,
    ('ZrO2', 'baddeleyite'): 5.150,
    ('BN', 'h-BN_binary'): 2.504,
    ('C', 'graphite'): 2.460,
}

# Map composition -> default prototype
COMPOSITION_PROTOTYPE = {
    'Si': 'diamond', 'Ge': 'diamond', 'C': 'diamond',
    'Cu': 'fcc', 'Au': 'fcc', 'Ag': 'fcc', 'Al': 'fcc', 'Ni': 'fcc', 'Pt': 'fcc',
    'W': 'bcc', 'Fe': 'bcc', 'Cr': 'bcc', 'Mo': 'bcc',
    'Co': 'hcp', 'Ti': 'hcp',
    'NaCl': 'rock_salt', 'TiN': 'rock_salt', 'TaN': 'rock_salt',
    'MgO': 'rock_salt', 'CaO': 'rock_salt', 'NiO': 'rock_salt',
    'GaAs': 'zincblende', 'GaP': 'zincblende', 'InP': 'zincblende',
    'SiC': 'zincblende', 'ZnS': 'zincblende',
    'GaN': 'wurtzite', 'AlN': 'wurtzite', 'ZnO': 'wurtzite', 'InN': 'wurtzite',
    'CaF2': 'fluorite', 'HfO2': 'fluorite', 'ZrO2': 'fluorite', 'CeO2': 'fluorite',
    'BaTiO3': 'perovskite', 'SrTiO3': 'perovskite',
    'Al2O3': 'corundum', 'Fe2O3': 'corundum',
    'TiO2': 'rutile', 'SnO2': 'rutile',
    'MgAl2O4': 'spinel',
    'BN': 'graphite',
}


# ===== Specification dataclasses =====

@dataclass
class CrystalSpec:
    """Specification for generating a crystal structure."""
    composition: str  # e.g., "SiO2", "TiN"
    prototype: str = None  # e.g., "rock_salt"; auto-detected if None
    lattice_param: float = None  # in Angstrom; uses default if None
    lattice_params: tuple = None  # (a, b, c) for non-cubic; overrides lattice_param
    lattice_angles: tuple = None  # (alpha, beta, gamma); default from prototype
    supercell: tuple = (1, 1, 1)  # replication


@dataclass
class AmorphousSpec:
    """Specification for retrieving an amorphous structure."""
    composition: str  # e.g., "SiO2"
    density: float = None  # target density in g/cm3; ignored if from library
    n_atoms: int = None  # target number of atoms
    source: str = 'library'  # 'library' or 'random' (future)


@dataclass
class HeterojunctionSpec:
    """Specification for building a heterojunction."""
    materials: list = None  # list of CrystalSpec/AmorphousSpec
    interfaces: list = None  # list of dicts with 'material_idx', 'miller_index'
    gap: float = 2.0  # Angstrom gap between materials
    vacuum: float = 15.0  # vacuum padding
    axis: int = 2  # stacking axis (0=x, 1=y, 2=z)
    thicknesses: list = None  # thickness for each material layer in Angstrom


@dataclass
class NanostructureSpec:
    """Specification for generating a nanostructure."""
    core: Union[CrystalSpec, AmorphousSpec] = None  # core material
    shells: list = None  # list of (spec, inner_radius, outer_radius)
    shape: str = 'cylinder'  # 'sphere', 'cylinder', 'slab'
    dimensions: dict = None  # shape-specific dimensions
    cell_padding: float = 3.0  # padding around nanostructure
    height: float = 15.0  # for cylinders


@dataclass
class SheetSpec:
    """Specification for generating a 2D sheet/monolayer structure."""
    composition: str  # e.g., "C" for graphene, "BN" for h-BN, "MoS2"
    prototype: str = None  # auto-detected if None
    lattice_param: float = None  # default used if None
    n_layers: int = 1  # number of layers (1 = monolayer)
    supercell: tuple = (1, 1, 1)  # replication in a,b directions
    vacuum: float = 15.0  # vacuum padding along c-axis


# ===== Generator functions =====

def generate_crystal(spec: CrystalSpec) -> Structure:
    """
    Generate a crystal structure from a specification.

    Uses the prototype database + pymatgen's Structure.from_spacegroup()
    for robust generation with proper symmetry.
    """
    composition = spec.composition

    # Determine prototype
    prototype_name = spec.prototype
    if prototype_name is None:
        prototype_name = COMPOSITION_PROTOTYPE.get(composition)
    if prototype_name is None:
        raise ValueError("Unknown composition '%s'. Specify a prototype." % composition)

    if prototype_name not in PROTOTYPES:
        raise ValueError("Unknown prototype '%s'. Available: %s" % (
            prototype_name, ', '.join(sorted(PROTOTYPES.keys()))))

    proto = PROTOTYPES[prototype_name]

    # Determine lattice parameter
    a = spec.lattice_param
    if a is None:
        # Look up default
        key = (composition, prototype_name)
        a = DEFAULT_LATTICE_PARAMS.get(key)
        if a is None:
            raise ValueError("No default lattice parameter for %s/%s. "
                             "Specify lattice_param." % (composition, prototype_name))

    # Build lattice
    if spec.lattice_params:
        a_val, b_val, c_val = spec.lattice_params
    else:
        ratio = proto['lattice_ratio']
        a_val = a
        b_val = a * ratio[1] / ratio[0] if ratio[0] > 0 else a
        c_val = a * ratio[2] / ratio[0] if ratio[0] > 0 else a

    if spec.lattice_angles:
        alpha, beta, gamma = spec.lattice_angles
    else:
        ratio = proto['lattice_ratio']
        alpha = ratio[3]
        beta = ratio[4]
        gamma = ratio[5]

    lattice = Lattice.from_parameters(a_val, b_val, c_val, alpha, beta, gamma)

    # Parse composition into element list
    elements = _parse_composition(composition)
    n_elements = len(elements)

    # Build species and positions
    species = []
    coords = []
    for site_info in proto['sites']:
        elem_idx = site_info['element']
        if elem_idx >= n_elements:
            raise ValueError("Prototype requires %d elements but composition '%s' has %d" %
                             (elem_idx + 1, composition, n_elements))
        species.append(elements[elem_idx])
        coords.append(site_info['position'])

    # Create structure using from_spacegroup for proper symmetry
    try:
        structure = Structure.from_spacegroup(
            proto['spacegroup'],
            lattice,
            species,
            coords,
        )
    except Exception:
        # Fallback: build directly
        structure = Structure(lattice, species, coords)

    # Apply supercell
    if spec.supercell != (1, 1, 1):
        structure = structure * spec.supercell

    return structure


def generate_amorphous(spec: AmorphousSpec, library: StructureLibrary = None) -> Structure:
    """
    Generate/retrieve an amorphous structure.

    Currently uses the structure library (no generative model).
    Future: could add random network generation, melt-quench simulation, etc.
    """
    if spec.source == 'library':
        if library is None:
            library = StructureLibrary()
            library.index()

        entry = library.get_amorphous(spec.composition)
        if entry is None:
            raise ValueError("No amorphous %s found in library. "
                             "Available: %s" % (
                                 spec.composition,
                                 ', '.join(e.composition for e in library.list_amorphous())))

        structure = library.get_structure(entry)

        # Optionally downsample atoms
        if spec.n_atoms and spec.n_atoms < len(structure):
            structure = _downsample_structure(structure, spec.n_atoms)

        return structure
    else:
        raise NotImplementedError("Random amorphous generation not yet implemented. "
                                  "Use source='library'.")


def generate_heterojunction(spec: HeterojunctionSpec,
                             library: StructureLibrary = None) -> dict:
    """
    Build a heterojunction structure from a specification.

    Returns dict with 'structure' and 'info'.
    """
    if library is None:
        library = StructureLibrary()
        library.index()

    if spec.materials is None or len(spec.materials) < 2:
        raise ValueError("Need at least 2 materials for a heterojunction")

    # Generate each component structure
    components = []
    for mat_spec in spec.materials:
        if isinstance(mat_spec, CrystalSpec):
            structure = generate_crystal(mat_spec)
            components.append({
                'structure': structure,
                'type': 'crystal',
                'composition': mat_spec.composition,
                'prototype': mat_spec.prototype or COMPOSITION_PROTOTYPE.get(mat_spec.composition, 'unknown'),
            })
        elif isinstance(mat_spec, AmorphousSpec):
            structure = generate_amorphous(mat_spec, library=library)
            components.append({
                'structure': structure,
                'type': 'amorphous',
                'composition': mat_spec.composition,
                'prototype': 'amorphous',
            })
        elif isinstance(mat_spec, SheetSpec):
            result = generate_sheet(mat_spec)
            components.append({
                'structure': result['structure'],
                'type': 'sheet',
                'composition': mat_spec.composition,
                'prototype': mat_spec.prototype or SHEET_COMPOSITION_MAP.get(mat_spec.composition, 'unknown'),
            })
        else:
            raise ValueError("Unknown spec type: %s" % type(mat_spec))

    # Build the heterojunction by stacking
    result = _stack_components(components, spec)

    return result


def generate_nanostructure(spec: NanostructureSpec,
                            library: StructureLibrary = None) -> dict:
    """
    Generate a nanostructure (nanoparticle, nanowire, nanosheet, or
    core-shell structure).

    Returns dict with 'structure' and 'info'.
    """
    if library is None:
        library = StructureLibrary()
        library.index()

    # Generate core structure (as a large enough supercell)
    if spec.core is None:
        raise ValueError("Must specify core material")

    shape = spec.shape
    dims = spec.dimensions or {}

    if isinstance(spec.core, CrystalSpec):
        # Make a supercell large enough for the desired shape
        core_bulk = generate_crystal(spec.core)
        if shape in ('sphere',):
            needed = dims.get('radius', 10.0) * 2 + 4.0
        elif shape == 'cylinder':
            needed_r = dims.get('radius', 5.0) * 2 + 4.0
            needed_z = dims.get('height', spec.height) + 4.0
            needed = max(needed_r, needed_z)
        else:
            needed = 20.0
        # Replicate enough times to cover the needed size
        rep = max(1, int(np.ceil(needed / min(core_bulk.lattice.abc))) + 1)
        core_bulk = core_bulk * [rep, rep, rep]
    elif isinstance(spec.core, AmorphousSpec):
        core_bulk = generate_amorphous(spec.core, library=library)
    else:
        raise ValueError("Unknown core spec type")

    # Clip to shape
    if shape == 'sphere':
        radius = dims.get('radius', 10.0)
        core_structure = _clip_to_sphere(core_bulk, radius)
        info = {'shape': 'sphere', 'radius': radius}

    elif shape == 'cylinder':
        radius = dims.get('radius', 5.0)
        height = dims.get('height', spec.height)
        axis = dims.get('axis', 2)
        core_structure = _clip_to_cylinder(core_bulk, radius, height, axis)
        info = {'shape': 'cylinder', 'radius': radius, 'height': height}

    elif shape == 'slab':
        thickness = dims.get('thickness', 10.0)
        miller = dims.get('miller', (0, 0, 1))
        core_structure = _clip_to_slab(core_bulk, miller, thickness)
        info = {'shape': 'slab', 'thickness': thickness, 'miller': miller}

    else:
        raise ValueError("Unknown shape: %s. Use 'sphere', 'cylinder', or 'slab'." % shape)

    # Add shells if specified
    if spec.shells:
        core_structure, shell_info = _add_shells(
            core_structure, spec.shells, library, shape, dims)
        info['shells'] = shell_info

    # Wrap in a proper cell
    final_structure = _wrap_in_cell(core_structure, spec.cell_padding,
                                     height=spec.height, shape=shape, dims=dims)

    info['n_atoms'] = len(final_structure)
    info['composition'] = str(final_structure.composition.reduced_formula)

    return {
        'structure': final_structure,
        'info': info,
    }


def generate_sheet(spec: SheetSpec) -> dict:
    """
    Generate a 2D sheet/monolayer structure.

    Supports graphene, h-BN, MoS2, WS2, MoSe2, phosphorene, etc.
    The sheet is placed at c=0.5 in the cell with vacuum padding.

    Returns dict with 'structure' and 'info'.
    """
    composition = spec.composition
    prototype_name = spec.prototype

    if prototype_name is None:
        prototype_name = SHEET_COMPOSITION_MAP.get(composition)

    if prototype_name is None:
        raise ValueError("Unknown 2D composition '%s'. Specify a prototype. "
                         "Available: %s" % (composition,
                         ', '.join(sorted(SHEET_PROTOTYPES.keys()))))

    proto = SHEET_PROTOTYPES[prototype_name]

    # Build lattice
    a = spec.lattice_param or proto['lattice_a']
    b = proto.get('lattice_b', a)  # defaults to a for hexagonal
    c = spec.vacuum if spec.vacuum > 5.0 else proto['lattice_c']
    angles = proto['angles']

    lattice = Lattice.from_parameters(a, b, c, angles[0], angles[1], angles[2])

    # Build species and positions
    species = []
    coords = []
    for atom_info in proto['atoms']:
        species.append(atom_info['element'])
        coords.append(atom_info['position'])

    # Create base structure (single unit cell)
    structure = Structure(lattice, species, coords)

    # Apply supercell (only a,b directions)
    if spec.supercell != (1, 1, 1):
        sa, sb = spec.supercell[0], spec.supercell[1]
        structure = structure * [sa, sb, 1]

    info = {
        'type': 'sheet',
        'prototype': prototype_name,
        'composition': composition,
        'n_atoms': len(structure),
        'n_layers': spec.n_layers,
        'lattice_a': a,
        'vacuum': c,
        'description': proto['description'],
    }

    return {
        'structure': structure,
        'info': info,
    }


# ===== Helper functions =====

def _parse_composition(formula: str) -> list[str]:
    """
    Parse a chemical formula into a list of elements.

    'SiO2' -> ['Si', 'O', 'O']
    'TiN' -> ['Ti', 'N']
    'BaTiO3' -> ['Ba', 'Ti', 'O', 'O', 'O']
    """
    import re
    # Match element symbol followed by optional count
    parts = re.findall(r'([A-Z][a-z]?)(\d*)', formula)
    elements = []
    for elem, count_str in parts:
        if not elem:
            continue
        count = int(count_str) if count_str else 1
        elements.extend([elem] * count)
    return elements


def _downsample_structure(structure, n_target):
    """Randomly downsample atoms from a structure."""
    n = len(structure)
    if n_target >= n:
        return structure
    indices = np.random.choice(n, n_target, replace=False)
    species = [structure[i].specie.symbol for i in indices]
    coords = [structure[i].frac_coords for i in indices]
    return Structure(structure.lattice, species, coords)


def _stack_components(components, spec):
    """Stack multiple component structures along an axis."""
    from pymatgen.core.surface import SlabGenerator

    axis = spec.axis
    gap = spec.gap
    vacuum = spec.vacuum

    # Process each component
    processed = []
    for i, comp in enumerate(components):
        structure = comp['structure']

        if comp['type'] == 'crystal':
            # Cut a slab if miller index specified
            if spec.interfaces and i < len(spec.interfaces):
                interface = spec.interfaces[i]
                miller = interface.get('miller_index', (0, 0, 1))
                thickness = (spec.thicknesses[i] if spec.thicknesses and i < len(spec.thicknesses)
                             else 8.0)
                try:
                    sg = SlabGenerator(
                        initial_structure=structure,
                        miller_index=miller,
                        min_slab_size=thickness,
                        min_vacuum_size=0,
                        center_slab=True,
                        lll_reduce=True,
                    )
                    slabs = sg.get_slabs()
                    if slabs:
                        structure = slabs[0]
                except Exception:
                    pass  # Use the bulk structure if slab generation fails

        processed.append(structure)

    # Stack along the specified axis
    if len(processed) < 2:
        raise ValueError("Need at least 2 components")

    # Determine common a, b dimensions (use the largest)
    all_abc = [s.lattice.abc for s in processed]
    a_common = max(abc[0] for abc in all_abc)
    b_common = max(abc[1] for abc in all_abc)

    # Calculate total z height
    z_offsets = []
    current_z = 0
    for structure in processed:
        z_offsets.append(current_z)
        current_z += structure.lattice.abc[axis] + gap
    total_z = current_z + vacuum

    # Build combined structure
    new_matrix = np.array([
        [a_common, 0, 0],
        [0, b_common, 0],
        [0, 0, total_z]
    ])
    new_lattice = Lattice(new_matrix)

    all_species = []
    all_coords = []

    for structure, z_offset in zip(processed, z_offsets):
        for site in structure:
            cart = site.coords.copy()
            cart[axis] += z_offset
            # Rescale x,y to common lattice
            cart[0] *= a_common / structure.lattice.abc[0]
            cart[1] *= b_common / structure.lattice.abc[1]
            frac = new_lattice.get_fractional_coords(cart)
            all_species.append(site.specie.symbol)
            all_coords.append(frac)

    combined = Structure(new_lattice, all_species, all_coords)

    info = {
        'type': 'heterojunction',
        'n_layers': len(processed),
        'layer_info': [{
            'composition': c['composition'],
            'type': c['type'],
            'prototype': c['prototype'],
        } for c in components],
        'gap': gap,
        'vacuum': vacuum,
        'total_z': total_z,
    }

    return {
        'structure': combined,
        'info': info,
    }


def _clip_to_sphere(structure, radius):
    """Clip a bulk structure to a sphere of given radius."""
    coords = np.array([site.coords for site in structure])
    species = [site.specie.symbol for site in structure]
    center = np.mean(coords, axis=0)
    distances = np.linalg.norm(coords - center, axis=1)
    mask = distances < radius
    selected_coords = coords[mask]
    selected_species = [s for s, m in zip(species, mask) if m]
    return selected_coords, selected_species, center


def _clip_to_cylinder(structure, radius, height, axis=2):
    """Clip a bulk structure to a cylinder."""
    coords = np.array([site.coords for site in structure])
    species = [site.specie.symbol for site in structure]
    center = np.mean(coords, axis=0)

    # For cylinder: radial distance in xy, height along z
    other_axes = [a for a in range(3) if a != axis]
    radial = np.sqrt(sum((coords[:, a] - center[a])**2 for a in other_axes))
    axial = np.abs(coords[:, axis] - center[axis])

    mask = (radial < radius) & (axial < height / 2)
    selected_coords = coords[mask]
    selected_species = [s for s, m in zip(species, mask) if m]
    return selected_coords, selected_species, center


def _clip_to_slab(structure, miller, thickness):
    """Create a slab from a bulk structure."""
    from pymatgen.core.surface import SlabGenerator
    try:
        sg = SlabGenerator(
            initial_structure=structure,
            miller_index=miller,
            min_slab_size=thickness,
            min_vacuum_size=0,
            center_slab=True,
            lll_reduce=True,
        )
        slabs = sg.get_slabs()
        if slabs:
            slab = slabs[0]
            coords = np.array([site.coords for site in slab])
            species = [site.specie.symbol for site in slab]
            center = np.mean(coords, axis=0)
            return coords, species, center
    except Exception:
        pass

    # Fallback: use full structure
    coords = np.array([site.coords for site in structure])
    species = [site.specie.symbol for site in structure]
    center = np.mean(coords, axis=0)
    return coords, species, center


def _add_shells(core_result, shells, library, shape, dims):
    """Add concentric shells around a core structure."""
    # core_result is (coords, species, center) tuple
    core_coords, core_species, center = core_result

    shell_info = []
    all_species = list(core_species)
    all_coords = list(core_coords)

    for shell_spec, inner_r, outer_r in shells:
        # Get shell material structure
        if isinstance(shell_spec, AmorphousSpec):
            shell_bulk = generate_amorphous(shell_spec, library=library)
        elif isinstance(shell_spec, CrystalSpec):
            shell_bulk = generate_crystal(shell_spec)
        else:
            continue

        shell_coords = np.array([site.coords for site in shell_bulk])
        shell_species_list = [site.specie.symbol for site in shell_bulk]

        # Reposition shell atoms: shift center, then select those in shell region
        shell_center = np.mean(shell_coords, axis=0)
        shell_coords = shell_coords - shell_center + center

        if shape == 'cylinder':
            other_axes = [a for a in range(3) if a != 2]
            radial = np.sqrt(sum((shell_coords[:, a] - center[a])**2 for a in other_axes))
            height = dims.get('height', 15.0)
            axial = np.abs(shell_coords[:, 2] - center[2])
            mask = (radial >= inner_r) & (radial < outer_r) & (axial < height / 2)
        elif shape == 'sphere':
            dist = np.linalg.norm(shell_coords - center, axis=1)
            mask = (dist >= inner_r) & (dist < outer_r)
        else:
            dist = np.linalg.norm(shell_coords - center, axis=1)
            mask = (dist >= inner_r) & (dist < outer_r)

        for i, m in enumerate(mask):
            if m:
                all_species.append(shell_species_list[i])
                all_coords.append(shell_coords[i])

        shell_info.append({
            'composition': shell_spec.composition,
            'inner_radius': inner_r,
            'outer_radius': outer_r,
            'n_atoms': int(sum(mask)),
        })

    return (np.array(all_coords), all_species, center), shell_info


def _wrap_in_cell(atoms_data, padding=3.0, height=15.0, shape='sphere', dims=None):
    """Wrap atom coordinates into a proper periodic cell."""
    # atoms_data can be (coords, species, center) or a Structure
    if isinstance(atoms_data, Structure):
        coords = np.array([site.coords for site in atoms_data])
        species = [site.specie.symbol for site in atoms_data]
        center = np.mean(coords, axis=0)
    else:
        coords, species, center = atoms_data

    if len(coords) == 0:
        raise ValueError("No atoms to wrap")

    # Shift to center at origin
    coords = coords - center

    # Determine cell dimensions
    ranges = coords.max(axis=0) - coords.min(axis=0)
    cell_dims = ranges + 2 * padding

    # Ensure minimum cell size
    for i in range(3):
        cell_dims[i] = max(cell_dims[i], 8.0)

    if shape == 'cylinder' and dims:
        diameter = 2 * dims.get('radius', 5.0) + 2 * padding
        cell_dims[0] = max(cell_dims[0], diameter)
        cell_dims[1] = max(cell_dims[1], diameter)
        cell_dims[2] = max(cell_dims[2], height + 2 * padding)

    # Center atoms in cell
    cell_center = cell_dims / 2
    shifted = coords + cell_center

    lattice = Lattice(np.diag(cell_dims))

    # Convert to fractional
    frac_coords = [lattice.get_fractional_coords(c) for c in shifted]

    return Structure(lattice, species, frac_coords)


def _wrap_in_cell_combined(all_coords, all_species, padding=3.0,
                            height=15.0, shape='sphere', dims=None):
    """Wrap combined atom list into a cell."""
    coords = np.array(all_coords)
    center = np.mean(coords, axis=0)
    return _wrap_in_cell((coords, all_species, center), padding, height, shape, dims)


# ===== High-level convenience functions =====

def quick_crystal(composition: str, prototype: str = None,
                  lattice_param: float = None) -> Structure:
    """Quick generation of a crystal structure by composition."""
    spec = CrystalSpec(
        composition=composition,
        prototype=prototype,
        lattice_param=lattice_param,
    )
    return generate_crystal(spec)


def quick_amorphous(composition: str, library: StructureLibrary = None) -> Structure:
    """Quick retrieval of an amorphous structure from the library."""
    spec = AmorphousSpec(composition=composition)
    return generate_amorphous(spec, library=library)


def quick_heterojunction(comp1: str, comp2: str,
                          type1: str = 'crystal', type2: str = 'amorphous',
                          miller: tuple = (1, 1, 1),
                          gap: float = 2.0, vacuum: float = 15.0) -> dict:
    """Quick generation of a heterojunction from two compositions."""
    materials = []
    if type1 == 'crystal':
        materials.append(CrystalSpec(composition=comp1))
    else:
        materials.append(AmorphousSpec(composition=comp1))

    if type2 == 'crystal':
        materials.append(CrystalSpec(composition=comp2))
    else:
        materials.append(AmorphousSpec(composition=comp2))

    spec = HeterojunctionSpec(
        materials=materials,
        interfaces=[{'miller_index': miller}, {'miller_index': (0, 0, 1)}],
        gap=gap,
        vacuum=vacuum,
    )
    return generate_heterojunction(spec)


def quick_nanoparticle(composition: str, radius: float = 10.0,
                        prototype: str = None) -> dict:
    """Quick generation of a spherical nanoparticle."""
    spec = NanostructureSpec(
        core=CrystalSpec(composition=composition, prototype=prototype),
        shape='sphere',
        dimensions={'radius': radius},
    )
    return generate_nanostructure(spec)


def quick_nanowire(composition: str, radius: float = 5.0,
                    height: float = 20.0, prototype: str = None) -> dict:
    """Quick generation of a cylindrical nanowire."""
    spec = NanostructureSpec(
        core=CrystalSpec(composition=composition, prototype=prototype),
        shape='cylinder',
        dimensions={'radius': radius, 'height': height},
        height=height,
    )
    return generate_nanostructure(spec)


def quick_gaa(core_comp: str = 'Si', shell1_comp: str = 'SiO2',
              shell2_comp: str = 'HfO2',
              core_radius: float = 5.0,
              shell1_outer: float = 8.0,
              shell2_outer: float = 10.0,
              height: float = 15.0) -> dict:
    """Quick generation of a GAA (Gate-All-Around) core-shell structure."""
    spec = NanostructureSpec(
        core=CrystalSpec(composition=core_comp),
        shells=[
            (AmorphousSpec(composition=shell1_comp), core_radius, shell1_outer),
            (AmorphousSpec(composition=shell2_comp), shell1_outer, shell2_outer),
        ],
        shape='cylinder',
        dimensions={'radius': shell2_outer, 'height': height},
        height=height,
    )
    return generate_nanostructure(spec)


if __name__ == "__main__":
    import warnings
    warnings.filterwarnings('ignore')

    print("=== Crystal Generation ===")
    # Diamond Si
    si = quick_crystal('Si')
    print("Si (diamond): %d atoms, a=%.3f" % (len(si), si.lattice.a))

    # Rock-salt TiN
    tin = quick_crystal('TiN')
    print("TiN (rock-salt): %d atoms, a=%.3f" % (len(tin), tin.lattice.a))

    # Perovskite BaTiO3
    bto = quick_crystal('BaTiO3')
    print("BaTiO3 (perovskite): %d atoms, a=%.3f" % (len(bto), bto.lattice.a))

    print("\n=== Amorphous from Library ===")
    try:
        asio2 = quick_amorphous('SiO2')
        print("a-SiO2: %d atoms" % len(asio2))
    except Exception as e:
        print("a-SiO2: Error - %s" % e)

    print("\n=== Heterojunction ===")
    try:
        hj = quick_heterojunction('Si', 'SiO2',
                                   type1='crystal', type2='amorphous',
                                   miller=(1, 1, 1))
        print("Si/a-SiO2: %d atoms" % len(hj['structure']))
        print("Info:", hj['info'])
    except Exception as e:
        print("Si/a-SiO2: Error - %s" % e)

    print("\n=== Nanoparticle ===")
    try:
        np_result = quick_nanoparticle('Si', radius=8.0)
        print("Si nanoparticle: %d atoms" % len(np_result['structure']))
        print("Info:", np_result['info'])
    except Exception as e:
        print("Si nanoparticle: Error - %s" % e)

    print("\n=== Nanowire ===")
    try:
        nw = quick_nanowire('Si', radius=5.0, height=15.0)
        print("Si nanowire: %d atoms" % len(nw['structure']))
        print("Info:", nw['info'])
    except Exception as e:
        print("Si nanowire: Error - %s" % e)
