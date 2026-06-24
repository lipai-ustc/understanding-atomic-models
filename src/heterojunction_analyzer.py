"""
heterojunction_analyzer.py - Analyze heterojunctions and surfaces.

Extends the basic pipeline to detect:
- Vacuum regions (low density along an axis)
- Multiple regions stacked along an axis
- Crystallinity per region (crystal/amorphous transitions)
- Composition per region
"""

import numpy as np
from scipy.signal import find_peaks
from pymatgen.core import Structure
from structure_loader import StructureData
from local_descriptors import get_neighbors, coordination_number, tetrahedral_order_parameter


def density_profile_along_axis(structure, axis=2, n_bins=80, gaussian_smooth=2.0):
    """
    Compute smoothed atomic density along an axis.
    Returns positions (Angstrom) and density (atoms/Ang^3).
    """
    coords = np.array([site.coords for site in structure])
    species = [site.specie.symbol for site in structure]

    positions = coords[:, axis]
    cell_length = structure.lattice.abc[axis]

    bin_edges = np.linspace(0, cell_length, n_bins + 1)
    bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2
    bin_width = cell_length / n_bins

    matrix = structure.lattice.matrix
    if axis == 0:
        cross_vecs = (matrix[1], matrix[2])
    elif axis == 1:
        cross_vecs = (matrix[0], matrix[2])
    else:
        cross_vecs = (matrix[0], matrix[1])
    cross_area = np.linalg.norm(np.cross(cross_vecs[0], cross_vecs[1]))

    counts, _ = np.histogram(positions, bins=bin_edges)
    density = counts / (bin_width * cross_area)

    # Gaussian smoothing
    if gaussian_smooth > 0:
        from scipy.ndimage import gaussian_filter1d
        density_smooth = gaussian_filter1d(density.astype(float), gaussian_smooth)
    else:
        density_smooth = density

    # Per-species
    species_profiles = {}
    for sp in sorted(set(species)):
        sp_indices = [i for i, s in enumerate(species) if s == sp]
        sp_positions = positions[sp_indices]
        sp_counts, _ = np.histogram(sp_positions, bins=bin_edges)
        sp_density = sp_counts / (bin_width * cross_area)
        if gaussian_smooth > 0:
            sp_density = gaussian_filter1d(sp_density.astype(float), gaussian_smooth)
        species_profiles[sp] = sp_density

    return {
        'positions': bin_centers,
        'density': density_smooth,
        'raw_counts': counts,
        'species_profiles': species_profiles,
        'cell_length': cell_length,
        'bin_width': bin_width,
    }


def detect_regions(density_profile, min_region_width=3.0):
    """
    Detect distinct regions along the axis based on density.

    Strategy: find vacuum regions (density near 0) and material regions
    (density above threshold). Material regions can be further analyzed.

    Returns list of regions: [{'type': 'vacuum'/'material', 'start': z, 'end': z}, ...]
    """
    positions = density_profile['positions']
    density = density_profile['density']
    bin_width = density_profile['bin_width']

    if len(density) == 0:
        return []

    max_density = np.max(density)
    vacuum_threshold = max_density * 0.05  # 5% of max = vacuum

    is_vacuum = density < vacuum_threshold

    # Find region boundaries
    regions = []
    current_type = 'vacuum' if is_vacuum[0] else 'material'
    region_start_idx = 0

    for i in range(1, len(density)):
        new_type = 'vacuum' if is_vacuum[i] else 'material'
        if new_type != current_type:
            # End current region
            regions.append({
                'type': current_type,
                'start': positions[region_start_idx] - bin_width / 2,
                'end': positions[i - 1] + bin_width / 2,
                'start_idx': region_start_idx,
                'end_idx': i - 1,
            })
            current_type = new_type
            region_start_idx = i

    # Last region
    regions.append({
        'type': current_type,
        'start': positions[region_start_idx] - bin_width / 2,
        'end': positions[len(density) - 1] + bin_width / 2,
        'start_idx': region_start_idx,
        'end_idx': len(density) - 1,
    })

    # Filter out tiny regions (artifacts)
    regions = [r for r in regions if r['end'] - r['start'] >= min_region_width
                or r['type'] == 'material']  # keep all material regions

    return regions


def get_atoms_in_region(structure, axis, z_min, z_max):
    """Get indices of atoms whose coord along axis is in [z_min, z_max]."""
    coords = np.array([site.coords for site in structure])
    positions = coords[:, axis]
    indices = np.where((positions >= z_min) & (positions < z_max))[0]
    return indices.tolist()


def analyze_region(structure, indices, cutoff=None):
    """
    Analyze a sub-region of a structure.

    Returns:
    - composition: formula
    - n_atoms: count
    - per_species_coordination: dict
    - crystallinity_estimate: based on bond length variance
    """
    if not indices:
        return None

    # Adaptive cutoff: use first nearest-neighbor distance * 1.15
    if cutoff is None:
        from global_metrics import compute_rdf
        rdf = compute_rdf(structure, r_max=6.0, n_bins=120)
        r = rdf['r']
        gr = rdf['gr']
        mask = (r > 0.5) & (r < 4.0)
        masked_gr = gr * mask
        fp_idx = np.argmax(masked_gr)
        if masked_gr[fp_idx] >= 1.0:
            cutoff = r[fp_idx] * 1.15
            cutoff = min(cutoff, 3.5)
        else:
            cutoff = 3.0

    species_list = [structure[i].specie.symbol for i in indices]
    coords = np.array([structure[i].coords for i in indices])

    # Composition
    species_count = {}
    for sp in species_list:
        species_count[sp] = species_count.get(sp, 0) + 1

    # Compute coordination using full structure (PBC), but only for atoms in region
    all_neighbors = structure.get_all_neighbors(cutoff)

    # Per-species coordination + bond length stats
    species_data = {}
    for sp in sorted(species_count.keys()):
        sp_atoms = [i for i in indices if structure[i].specie.symbol == sp]
        cn_vals = []
        bond_lengths = []
        q_tet_vals = []

        for atom_idx in sp_atoms:
            nbrs = all_neighbors[atom_idx]
            cn_vals.append(len(nbrs))
            for n in nbrs:
                bond_lengths.append(n.nn_distance)

            # Tetrahedral order parameter
            if len(nbrs) >= 4:
                vectors = np.array([np.array(n.coords) - structure[atom_idx].coords
                                     for n in nbrs])
                norms = np.linalg.norm(vectors, axis=1, keepdims=True)
                norms = np.where(norms > 0, norms, 1)
                unit_vecs = vectors / norms

                sum_val = 0.0
                count = 0
                for j in range(len(unit_vecs)):
                    for k in range(j + 1, len(unit_vecs)):
                        cos_angle = np.dot(unit_vecs[j], unit_vecs[k])
                        sum_val += (cos_angle + 1.0/3.0) ** 2
                        count += 1
                q_tet = 1.0 - (3.0/8.0) * sum_val / max(count, 1)
                q_tet_vals.append(q_tet)

        # Stats
        cn_mean = float(np.mean(cn_vals)) if cn_vals else 0
        cn_std = float(np.std(cn_vals)) if cn_vals else 0
        bl_std = float(np.std(bond_lengths)) if bond_lengths else 0
        bl_mean = float(np.mean(bond_lengths)) if bond_lengths else 0
        q_tet_mean = float(np.mean(q_tet_vals)) if q_tet_vals else 0
        q_tet_std = float(np.std(q_tet_vals)) if q_tet_vals else 0

        # Coordination distribution
        cn_dist = {}
        for v in cn_vals:
            cn_dist[v] = cn_dist.get(v, 0) + 1

        species_data[sp] = {
            'count': len(sp_atoms),
            'cn_mean': cn_mean,
            'cn_std': cn_std,
            'cn_distribution': cn_dist,
            'bond_length_mean': bl_mean,
            'bond_length_std': bl_std,
            'q_tet_mean': q_tet_mean,
            'q_tet_std': q_tet_std,
        }

    # Estimate crystallinity from bond length variance
    # Crystals: bond lengths very consistent (std < 0.05 Ang)
    # Amorphous: bond lengths spread (std > 0.1 Ang)
    overall_bl_std = float(np.mean([d['bond_length_std'] for d in species_data.values()]))
    overall_cn_std = float(np.mean([d['cn_std'] for d in species_data.values()]))

    # Heuristic: low bl_std AND low cn_std => crystalline
    if overall_bl_std < 0.08 and overall_cn_std < 0.3:
        crystallinity_estimate = 'crystalline'
    elif overall_bl_std > 0.15 or overall_cn_std > 0.7:
        crystallinity_estimate = 'amorphous'
    else:
        crystallinity_estimate = 'mixed/disordered'

    return {
        'n_atoms': len(indices),
        'composition': species_count,
        'species_data': species_data,
        'overall_bl_std': overall_bl_std,
        'overall_cn_std': overall_cn_std,
        'crystallinity_estimate': crystallinity_estimate,
    }


def analyze_heterojunction(structure_data, axis=2):
    """
    Full analysis of a potential heterojunction structure.

    Returns dict describing what was found:
    - has_vacuum: bool
    - n_material_regions: int
    - regions: list of region descriptions
    - is_heterojunction: bool (multiple distinct material regions)
    """
    structure = structure_data.structure

    # Compute density profile
    density_data = density_profile_along_axis(structure, axis=axis)

    # Detect regions
    regions = detect_regions(density_data)

    # Analyze each material region
    material_regions = []
    for region in regions:
        if region['type'] == 'vacuum':
            continue

        # Use middle 60% to avoid boundary effects
        z_span = region['end'] - region['start']
        z_margin = z_span * 0.2
        indices = get_atoms_in_region(structure, axis,
                                        region['start'] + z_margin,
                                        region['end'] - z_margin)
        if not indices:
            continue

        analysis = analyze_region(structure, indices)
        if analysis is None:
            continue

        analysis['z_range'] = (region['start'], region['end'])
        analysis['thickness'] = region['end'] - region['start']
        material_regions.append(analysis)

    # Determine if heterojunction
    has_vacuum = any(r['type'] == 'vacuum' and r['end'] - r['start'] > 3.0
                     for r in regions)
    n_material = len(material_regions)

    # Heterojunction if 2+ material regions OR 1 region with mixed crystallinity
    is_heterojunction = False
    has_amorphous = False
    has_crystalline = False

    if n_material >= 2:
        is_heterojunction = True
    elif n_material == 1:
        # Check if single region has crystal/amorphous mix
        # Split it in half along z and compare
        region = material_regions[0]
        z_mid = (region['z_range'][0] + region['z_range'][1]) / 2

        bottom_idx = get_atoms_in_region(structure, axis, region['z_range'][0], z_mid)
        top_idx = get_atoms_in_region(structure, axis, z_mid, region['z_range'][1])

        if bottom_idx and top_idx:
            bottom = analyze_region(structure, bottom_idx)
            top = analyze_region(structure, top_idx)

            if (bottom['crystallinity_estimate'] != top['crystallinity_estimate']
                or set(bottom['composition'].keys()) != set(top['composition'].keys())):
                is_heterojunction = True

                # Replace single region with two halves
                bottom['z_range'] = (region['z_range'][0], z_mid)
                bottom['thickness'] = z_mid - region['z_range'][0]
                top['z_range'] = (z_mid, region['z_range'][1])
                top['thickness'] = region['z_range'][1] - z_mid
                material_regions = [bottom, top]

    for r in material_regions:
        if r['crystallinity_estimate'] == 'amorphous':
            has_amorphous = True
        elif r['crystallinity_estimate'] == 'crystalline':
            has_crystalline = True

    return {
        'has_vacuum': has_vacuum,
        'n_material_regions': len(material_regions),
        'is_heterojunction': is_heterojunction,
        'has_amorphous': has_amorphous,
        'has_crystalline': has_crystalline,
        'material_regions': material_regions,
        'density_profile': density_data,
        'all_regions': regions,
    }


def describe_heterojunction(hj_analysis):
    """Build a human-readable description of a heterojunction analysis."""
    parts = []

    if hj_analysis['is_heterojunction']:
        parts.append("Heterojunction structure detected")
        parts.append("%d distinct material regions along z-axis" %
                     hj_analysis['n_material_regions'])

        for i, region in enumerate(hj_analysis['material_regions']):
            comp_str = ' '.join('%s%d' % (s, n)
                                  for s, n in sorted(region['composition'].items()))
            parts.append("  Region %d (%.1f-%.1f Ang, %.1f Ang thick): %s, %s" % (
                i + 1,
                region['z_range'][0], region['z_range'][1],
                region['thickness'],
                comp_str,
                region['crystallinity_estimate']))
            for sp, data in sorted(region['species_data'].items()):
                parts.append("    %s: CN_mean=%.1f (std=%.2f), bond_length_std=%.3f, q_tet=%.2f" % (
                    sp, data['cn_mean'], data['cn_std'],
                    data['bond_length_std'], data['q_tet_mean']))

        if hj_analysis['has_vacuum']:
            parts.append("Has vacuum region (surface or supported structure)")
    else:
        parts.append("Single material region (not a heterojunction)")

    return '\n'.join(parts)


if __name__ == "__main__":
    import warnings; warnings.filterwarnings('ignore')
    from structure_loader import load_single_cif

    from pathlib import Path
    project_root = Path(__file__).resolve().parent.parent
    hj_dir = str(project_root / "Heterojunctions")

    # Test on built heterojunctions
    test_files = ['Si111_aSiO2.cif', 'Si100_aSi.cif', 'TiN100_aHfO2.cif']

    for fname in test_files:
        path = hj_dir + '/' + fname
        try:
            sd = load_single_cif(path)
            print("=" * 70)
            print("FILE: %s (%d atoms)" % (fname, sd.n_atoms))

            analysis = analyze_heterojunction(sd, axis=2)
            print(describe_heterojunction(analysis))
            print()
        except Exception as e:
            import traceback
            print("Error:", e)
            traceback.print_exc()
