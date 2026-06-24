"""
web_utils.py - JSON serialization utilities for the web API.

Converts pymatgen structures, numpy arrays, and analysis results into
JSON-serializable Python objects (dicts, lists, strings, numbers).
"""

import numpy as np
from pymatgen.core import Structure, Element
from dataclasses import asdict, is_dataclass


def _convert(obj):
    """Recursively convert numpy arrays and other non-JSON types."""
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, dict):
        return {k: _convert(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_convert(v) for v in obj]
    if is_dataclass(obj) and not isinstance(obj, type):
        return {k: _convert(v) for k, v in asdict(obj).items()}
    if isinstance(obj, Element):
        return str(obj)
    if isinstance(obj, frozenset):
        return sorted(obj)
    return obj


def structure_to_dict(structure):
    """
    Convert a pymatgen Structure to a JSON-serializable dict.

    Returns dict with keys:
        lattice: {a, b, c, alpha, beta, gamma, matrix}
        species: list of element symbols
        coords: list of [x, y, z] fractional coordinates
        cartesian_coords: list of [x, y, z] Cartesian coordinates
        composition: {element: count}
        n_atoms: int
        formula: str (reduced formula)
    """
    lattice = structure.lattice
    species = [site.specie.symbol for site in structure]
    comp = structure.composition

    return {
        'lattice': {
            'a': float(lattice.a),
            'b': float(lattice.b),
            'c': float(lattice.c),
            'alpha': float(lattice.alpha),
            'beta': float(lattice.beta),
            'gamma': float(lattice.gamma),
            'matrix': _convert(lattice.matrix.tolist()),
        },
        'species': species,
        'coords': _convert(structure.frac_coords.tolist()),
        'cartesian_coords': _convert(structure.cart_coords.tolist()),
        'composition': {str(el): int(cnt) for el, cnt in comp.items()},
        'n_atoms': len(structure),
        'formula': str(comp.reduced_formula),
    }


def structure_to_pdb(structure, region_labels=None):
    """
    Convert a pymatgen Structure to PDB format string.

    PDB is the most robust format for NGL Viewer. Adds chain IDs
    for region-based coloring when region_labels is provided.

    Args:
        structure: pymatgen Structure
        region_labels: optional list of region labels (e.g., ['A', 'A', 'B', ...])

    Returns:
        PDB format string
    """
    lattice = structure.lattice
    lines = []

    # CRYST1 record
    lines.append('CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f P 1            1' % (
        lattice.a, lattice.b, lattice.c,
        lattice.alpha, lattice.beta, lattice.gamma))

    # ATOM records
    for i, site in enumerate(structure):
        serial = i + 1
        elem = site.specie.symbol
        name = '%-2s' % elem  # atom name, left-justified
        res_name = 'MOL'
        chain = 'A'
        if region_labels and i < len(region_labels):
            chain = region_labels[i]
        res_seq = 1
        x, y, z = site.coords  # Cartesian coords
        occ = 1.00
        temp = 0.00
        seg_id = '    '
        charge = '  '

        # PDB ATOM format (columns)
        # 1-6   'ATOM  ' or 'HETATM'
        # 7-11  serial
        # 13-16 atom name
        # 17    altLoc
        # 18-20 resName
        # 22    chainID
        # 23-26 resSeq
        # 27    iCode
        # 31-38 x
        # 39-46 y
        # 47-54 z
        # 55-60 occupancy
        # 61-66 tempFactor
        # 73-76 segID
        # 77-78 element
        # 79-80 charge

        atom_type = 'HETATM' if len(elem) > 1 else 'ATOM  '
        line = '%s%5d %-4s%1s%3s %1s%4d%1s   %8.3f%8.3f%8.3f%6.2f%6.2f      %4s%2s%2s' % (
            atom_type, serial % 100000, name, '', res_name,
            chain, res_seq % 10000, '',
            x, y, z, occ, temp,
            seg_id, elem.rjust(2), charge)
        lines.append(line)

    # END record
    lines.append('END')

    return '\n'.join(lines) + '\n'


def description_to_dict(desc):
    """
    Convert a StructureDescription dataclass to a JSON-serializable dict.

    Strips raw_analysis to keep the response manageable.
    """
    d = _convert(desc)
    # Remove raw_analysis (too large, contains duplicate data)
    d.pop('raw_analysis', None)
    # Clean up regions: keep only display-relevant fields
    if 'regions' in d:
        clean_regions = []
        for r in d['regions']:
            clean_regions.append({
                'compound': r.get('compound', ''),
                'n_atoms': r.get('n_atoms', 0),
                'shape': r.get('shape', 'unknown'),
                'crystallinity': r.get('crystallinity', 'unknown'),
                'composition': r.get('composition', {}),
                'cn_mean': r.get('cn_mean', 0),
                'cn_std': r.get('cn_std', 0),
            })
        d['regions'] = clean_regions
    return d


def segmentation_to_dict(seg_result):
    """
    Convert segment_and_describe() result to a JSON-serializable dict.

    This is the full segmentation data used for visualization,
    including per-region atom indices.
    """
    regions = []
    for r in seg_result.get('regions', []):
        region = {
            'compound': r.get('compound', ''),
            'n_atoms': r.get('n_atoms', 0),
            'shape': r.get('shape', 'unknown'),
            'crystallinity': r.get('crystallinity', 'unknown'),
            'composition': _convert(r.get('composition', {})),
            'cn_mean': float(r.get('cn_mean', 0)),
            'cn_std': float(r.get('cn_std', 0)),
            'indices': _convert(r.get('indices', [])),
            'sub_labels': _convert(r.get('sub_labels', [])),
            'cluster_id': r.get('cluster_id', 0),
        }
        regions.append(region)

    return {
        'labels': _convert(seg_result.get('labels', [])),
        'regions': regions,
        'n_regions': seg_result.get('n_regions', 0),
        'cutoff': float(seg_result.get('cutoff', 0)),
    }


# Region color palette (distinct, colorblind-friendly)
REGION_COLORS = [
    '#4E79A7',  # blue
    '#F28E2B',  # orange
    '#E15759',  # red
    '#76B7B2',  # teal
    '#59A14F',  # green
    '#EDC948',  # yellow
    '#B07AA1',  # purple
    '#FF9DA7',  # pink
    '#9C755F',  # brown
    '#BAB0AC',  # gray
]


def assign_region_labels(n_atoms, regions):
    """
    Assign a letter label (A, B, C, ...) to each atom based on region membership.

    Args:
        n_atoms: total number of atoms
        regions: list of region dicts with 'indices' key

    Returns:
        list of single-letter labels, one per atom
    """
    labels = ['X'] * n_atoms
    for i, region in enumerate(regions):
        letter = chr(ord('A') + i % 26)
        for idx in region.get('indices', []):
            if 0 <= idx < n_atoms:
                labels[idx] = letter
    return labels


def get_region_colors(n_regions):
    """
    Get a list of hex color strings, one per region.

    Args:
        n_regions: number of regions

    Returns:
        list of color hex strings
    """
    if n_regions <= len(REGION_COLORS):
        return REGION_COLORS[:n_regions]
    # Cycle if more regions than colors
    colors = list(REGION_COLORS)
    while len(colors) < n_regions:
        colors.append(REGION_COLORS[len(colors) % len(REGION_COLORS)])
    return colors
