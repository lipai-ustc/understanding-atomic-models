"""
shape_recognizer.py - Recognize the geometric shape of atomic clusters.

The key insight: we don't need strict topology (ring counting, Euler theorem).
We need to answer the same questions our eyes answer when looking at a structure:
1. What does each atom see locally? (coordination, element identity)
2. What SHAPE does a group of atoms form? (sphere, cylinder, shell, slab, etc.)

This module implements shape recognition from atomic coordinates:
- Group atoms by composition or local environment
- Compute shape descriptors (aspect ratios, convex hull, hollow/solid)
- Classify the shape into known categories
"""

import numpy as np
from scipy.spatial import ConvexHull
from pymatgen.core import Structure


def group_atoms_by_element(structure):
    """Return dict: element_symbol -> list of atom indices."""
    groups = {}
    for i, site in enumerate(structure):
        sp = site.specie.symbol
        if sp not in groups:
            groups[sp] = []
        groups[sp].append(i)
    return groups


def group_atoms_by_local_env(structure, cutoff=3.0):
    """
    Group atoms by their local coordination environment.

    Returns dict: env_key -> list of indices
    env_key = (element, dominant_cn, set of neighbor_elements)
    """
    all_neighbors = structure.get_all_neighbors(cutoff)

    groups = {}
    species_list = [site.specie.symbol for site in structure]

    for i, site in enumerate(structure):
        sp = site.specie.symbol
        nbrs = all_neighbors[i]
        cn = len(nbrs)
        nbr_species = sorted(set([n.specie.symbol for n in nbrs]))

        # Round CN to nearest integer for grouping
        cn_round = max(1, round(cn))
        key = (sp, cn_round, tuple(nbr_species))

        if key not in groups:
            groups[key] = []
        groups[key].append(i)

    return groups


def compute_shape_descriptor(coords):
    """
    Compute shape descriptors from a set of 3D coordinates.

    Returns dict with:
    - principal_axes: lengths of 3 principal components (sorted largest first)
    - aspect_ratios: b/a, c/a (where a >= b >= c)
    - convex_hull_volume: volume of convex hull
    - convex_hull_surface: surface area of convex hull
    - centroid: center of mass
    - is_hollow: whether the shape is hollow (shell vs solid)
    - radius_mean, radius_std: mean/std of distances from centroid
    - n_atoms: number of atoms
    - compactness: how sphere-like the shape is
    """
    if len(coords) < 4:
        # Can't compute hull with <4 points
        centroid = np.mean(coords, axis=0)
        radii = np.linalg.norm(coords - centroid, axis=1)
        return {
            'principal_axes': np.array([0, 0, 0]),
            'aspect_ratios': (1.0, 1.0),
            'convex_hull_volume': 0,
            'convex_hull_surface': 0,
            'centroid': centroid,
            'is_hollow': False,
            'hollow_ratio': 0,
            'radius_mean': float(np.mean(radii)),
            'radius_std': float(np.std(radii)),
            'n_atoms': len(coords),
            'compactness': 1.0,
            'fill_ratio': 0.5,
        }

    centroid = np.mean(coords, axis=0)
    centered = coords - centroid

    # Principal component analysis
    cov = np.cov(centered.T)
    eigenvalues, eigenvectors = np.linalg.eigh(cov)

    # Sort by eigenvalue (largest first)
    idx = np.argsort(eigenvalues)[::-1]
    eigenvalues = eigenvalues[idx]

    # Principal axes lengths (sqrt of eigenvalue = spread along that axis)
    axes = np.sqrt(eigenvalues)

    # Aspect ratios: b/a, c/a (a >= b >= c)
    a, b, c = axes[0], axes[1], axes[2]
    if a > 0:
        aspect_ba = b / a
        aspect_ca = c / a
    else:
        aspect_ba = 1.0
        aspect_ca = 1.0

    # Convex hull
    try:
        hull = ConvexHull(centered)
        hull_volume = hull.volume
        hull_surface = hull.area
    except Exception:
        hull_volume = 0
        hull_surface = 0

    # Hollow detection
    # Method: compare expected atom count for a solid sphere vs actual count
    # A solid sphere of radius R has volume 4/3*pi*R^3
    # If atoms are at density rho, expected count = rho * 4/3*pi*R^3
    # A hollow shell has much fewer atoms than expected for a solid sphere
    radii = np.linalg.norm(centered, axis=1)
    r_mean = float(np.mean(radii))
    r_std = float(np.std(radii))

    # Atom density estimate
    if hull_volume > 0 and len(coords) > 3:
        atom_density = len(coords) / hull_volume  # atoms per Ang^3
        # For a sphere of radius r_mean, expected atom count if solid:
        expected_count = atom_density * (4.0/3.0) * np.pi * r_mean**3
        # Hollow ratio: how much of the expected solid sphere volume is missing
        hollow_ratio = 1.0 - (len(coords) / max(expected_count, 1))
        # Clamp to [0, 1]
        hollow_ratio = max(0.0, min(1.0, hollow_ratio))
        is_hollow = hollow_ratio > 0.4  # >40% volume missing = hollow
    else:
        hollow_ratio = 0.0
        is_hollow = False

    # Compactness: how sphere-like (1.0 = perfect sphere)
    # Perfect sphere: all radii equal, aspect ratios = 1.0
    # Use radius consistency + aspect ratio consistency
    if r_mean > 0:
        radius_consistency = 1.0 - r_std / r_mean  # 1.0 = all same radius
        aspect_consistency = min(aspect_ba, aspect_ca)  # 1.0 = all axes equal
        compactness = radius_consistency * aspect_consistency
    else:
        compactness = 1.0

    # Fill ratio: distinguish bulk (atoms fill entire convex hull) from
    # nanostructures (atoms concentrated in center, large empty space).
    # For bulk crystals: hull is roughly the cell, filled densely.
    # For spheres/cylinders cut from bulk: hull is a large box around them.
    # We estimate: what fraction of the hull volume would a bulk material
    # of this composition occupy at the same atom count?
    # Approach: use a reasonable reference density (0.04 atoms/A³ for
    # typical inorganic crystals). If observed density is close to this,
    # fill_ratio is high → bulk. If much lower → nanostructure.
    if hull_volume > 0:
        observed_density = len(coords) / hull_volume  # atoms per A³
        reference_density = 0.035  # typical bulk: ~0.03-0.06 atoms/A³
        fill_ratio = min(1.0, observed_density / reference_density)
    else:
        fill_ratio = 0.5

    return {
        'principal_axes': axes,
        'aspect_ratios': (aspect_ba, aspect_ca),
        'convex_hull_volume': hull_volume,
        'convex_hull_surface': hull_surface,
        'centroid': centroid,
        'is_hollow': is_hollow,
        'hollow_ratio': hollow_ratio,
        'radius_mean': r_mean,
        'radius_std': r_std,
        'n_atoms': len(coords),
        'compactness': compactness,
        'fill_ratio': fill_ratio,
    }


def classify_shape(descriptor):
    """
    Classify the shape from a shape descriptor.

    Returns one of:
    - 'bulk' (periodic cell, atoms fill bounding box uniformly)
    - 'sphere' (nanoparticle)
    - 'hollow_sphere' (fullerene shell)
    - 'cylinder' (nanowire)
    - 'hollow_cylinder' (nanotube)
    - 'slab' (thin film)
    - 'hollow_slab' (thin shell, surface structure)
    - 'irregular' (no clear shape)
    """
    ba, ca = descriptor['aspect_ratios']
    is_hollow = descriptor['is_hollow']
    compactness = descriptor['compactness']
    r_std_ratio = descriptor['radius_std'] / max(descriptor['radius_mean'], 0.01)
    # Fill ratio: how much of the convex hull is actually occupied vs empty
    # For bulk: most atoms are deep inside, convex hull fills cell → high fill
    # For sphere/cylinder/slab: atoms cut from bulk, large empty space in hull
    fill_ratio = descriptor.get('fill_ratio', 0.5)

    # ---- Distinguish bulk from sphere ----
    # Both can have ba ~ 1, ca ~ 1 (cubic cell ≈ sphere).
    # But bulk fills the convex hull densely, while a sphere has large
    # empty corner regions in the hull.
    if ba > 0.7 and ca > 0.7:
        if fill_ratio > 0.35:
            # Dense packing throughout the hull → bulk/periodic cell
            return 'bulk'
        if is_hollow:
            if r_std_ratio < 0.15:
                return 'hollow_sphere'
            else:
                return 'hollow_sphere_irregular'
        else:
            if r_std_ratio < 0.3:
                return 'sphere'
            else:
                return 'sphere_disordered'

    # Slab-like: one axis much shorter
    if ca < 0.4:
        if fill_ratio > 0.35:
            return 'bulk'  # thin cell, but atoms fill it → slab-like periodic
        if is_hollow:
            return 'hollow_slab'
        else:
            return 'slab'

    # Cylinder-like: two short axes, one long
    if ba < 0.5:
        if fill_ratio > 0.35:
            return 'bulk'  # long narrow cell, atoms fill it → wire-like periodic
        if is_hollow:
            return 'hollow_cylinder'
        else:
            return 'cylinder'

    # Intermediate shapes - check fill ratio
    if fill_ratio > 0.35:
        return 'bulk'

    return 'irregular'


def analyze_structure_shapes(structure, cutoff=3.0):
    """
    Full shape analysis of a structure.

    1. Group atoms by element
    2. For each group, compute shape descriptor
    3. Classify the shape
    4. Also analyze the overall structure shape
    """
    # Group by element
    element_groups = group_atoms_by_element(structure)

    all_coords = np.array([site.coords for site in structure])
    overall_shape = compute_shape_descriptor(all_coords)
    overall_class = classify_shape(overall_shape)

    # Per-element shapes
    element_shapes = {}
    for sp, indices in sorted(element_groups.items()):
        coords = np.array([structure[i].coords for i in indices])
        desc = compute_shape_descriptor(coords)
        shape_class = classify_shape(desc)

        # Also get local coordination info
        all_nbrs = structure.get_all_neighbors(cutoff)
        cn_vals = [len(all_nbrs[i]) for i in indices]
        cn_mean = float(np.mean(cn_vals)) if cn_vals else 0
        cn_std = float(np.std(cn_vals)) if cn_vals else 0

        # Neighbor element composition
        nbr_elements = {}
        for i in indices:
            for n in all_nbrs[i]:
                nsp = n.specie.symbol
                nbr_elements[nsp] = nbr_elements.get(nsp, 0) + 1

        element_shapes[sp] = {
            'n_atoms': len(indices),
            'shape_descriptor': desc,
            'shape_class': shape_class,
            'cn_mean': cn_mean,
            'cn_std': cn_std,
            'neighbor_elements': nbr_elements,
            'is_periodic': any(structure.pbc),
        }

    return {
        'overall_shape': overall_shape,
        'overall_class': overall_class,
        'element_shapes': element_shapes,
        'n_atoms': len(structure),
        'composition': str(structure.composition),
    }


def describe_shapes(shape_analysis):
    """Build a human-readable description from shape analysis."""
    parts = []

    overall = shape_analysis['overall_shape']
    overall_class = shape_analysis['overall_class']

    parts.append("Overall shape: %s" % overall_class)
    ba, ca = overall['aspect_ratios']
    parts.append("  Aspect ratios: b/a=%.2f, c/a=%.2f" % (ba, ca))
    parts.append("  Hollow: %s (ratio=%.2f)" % (overall['is_hollow'], overall['hollow_ratio']))
    parts.append("  Compactness: %.2f" % overall['compactness'])

    # Per-element descriptions
    for sp, info in sorted(shape_analysis['element_shapes'].items()):
        desc = info['shape_descriptor']
        parts.append("")
        parts.append("%s atoms (%d): shape=%s, CN=%.1f (std=%.2f)" % (
            sp, info['n_atoms'], info['shape_class'],
            info['cn_mean'], info['cn_std']))
        if info['neighbor_elements']:
            nbr_str = ', '.join('%s:%d' % (s, n)
                                  for s, n in sorted(info['neighbor_elements'].items()))
            parts.append("  Neighbors: %s" % nbr_str)
        ba_s, ca_s = desc['aspect_ratios']
        parts.append("  Aspect ratios: b/a=%.2f, c/a=%.2f" % (ba_s, ca_s))
        parts.append("  Radius: mean=%.2f, std=%.2f" % (desc['radius_mean'], desc['radius_std']))
        parts.append("  Hollow: %s (ratio=%.2f)" % (desc['is_hollow'], desc['hollow_ratio']))

    return '\n'.join(parts)

if __name__ == "__main__":
    import warnings; warnings.filterwarnings('ignore')
    from structure_loader import load_cif_directory, load_single_cif

    from pathlib import Path
    project_root = Path(__file__).resolve().parent.parent
    cif_dir = str(project_root / "CIF" / "CIF")
    ms_dir = str(project_root / "MS-Structures")
    hj_dir = str(project_root / "Heterojunctions")

    print("=== diamond-Si (bulk crystal) ===")
    structures = load_cif_directory(cif_dir)
    sd = structures['diamond-Si']
    analysis = analyze_structure_shapes(sd.structure)
    print(describe_shapes(analysis))

    print()
    print("=== amorphous-Si ===")
    sd = structures['amorphous-Si-mp-1245041']
    analysis = analyze_structure_shapes(sd.structure)
    pr