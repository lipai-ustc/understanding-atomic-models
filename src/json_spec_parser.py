"""
json_spec_parser.py — Parse and validate the JSON structure generation spec.

Takes a JSON dict (from user, LLM, or file) and produces a validated,
normalized Spec object with all defaults filled in.
"""

from dataclasses import dataclass, field
from typing import Optional, List, Dict


@dataclass
class RegionSpec:
    """Normalized specification for one material region."""
    id: str
    type: str              # "crystal" or "amorphous"
    composition: str        # e.g. "Si", "SiO2", "TiN"
    thickness: float        # z extent in Angstroms
    gap_above: float = 0.0  # gap to next region above

    # Crystal-specific
    prototype: Optional[str] = None     # None = auto
    supercell: Optional[List[int]] = None  # None = auto
    orientation: Optional[List[int]] = None  # None = default

    # Amorphous-specific
    source: str = "library"
    density_override: Optional[float] = None


@dataclass
class BoxSpec:
    """Global box parameters."""
    xy: List[float] = field(default_factory=lambda: [15.0, 15.0])
    vacuum: float = 15.0
    delete_conflicts: bool = True
    conflict_cutoff: float = 0.6
    conflict_preference: str = "amorphous"


@dataclass
class StructureSpec:
    """Complete structure generation specification."""
    name: str
    description: str = ""
    box: BoxSpec = field(default_factory=BoxSpec)
    regions: List[RegionSpec] = field(default_factory=list)


# ===== Prototype → lattice parameter lookup =====
# Approximate cubic lattice constant for common crystals (Å)
PROTOTYPE_LATTICE = {
    'diamond':    {'Si': 5.43, 'Ge': 5.66, 'C': 3.57},
    'fcc':        {'Cu': 3.61, 'Au': 4.08, 'Ag': 4.09, 'Al': 4.05,
                   'Ni': 3.52, 'Pt': 3.92, 'Pd': 3.89},
    'bcc':        {'W': 3.16, 'Fe': 2.87, 'Cr': 2.88, 'Mo': 3.15},
    'hcp':        {'Co': 1.17, 'Ti': 1.18},  # a; c/a = 1.633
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


def parse_json_spec(data: dict) -> StructureSpec:
    """Parse and validate a JSON structure spec."""

    # --- Box ---
    box_data = data.get('box', {})
    box = BoxSpec(
        xy=box_data.get('xy', [15.0, 15.0]),
        vacuum=box_data.get('vacuum', 15.0),
        delete_conflicts=box_data.get('delete_conflicts', True),
        conflict_cutoff=box_data.get('conflict_cutoff', 0.6),
        conflict_preference=box_data.get('conflict_preference', 'amorphous'),
    )

    # --- Regions ---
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


def get_lattice_constant(prototype: str, composition: str) -> float:
    """Get approximate lattice constant for a crystal."""
    comp_map = PROTOTYPE_LATTICE.get(prototype, {})
    if composition in comp_map:
        return comp_map[composition]
    # Try just the element part
    import re
    elem = re.match(r'([A-Z][a-z]?)', composition)
    if elem:
        for comp, a in comp_map.items():
            if comp.startswith(elem.group(1)):
                return a
    return 4.0  # fallback
