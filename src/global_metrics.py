"""
global_metrics.py - Compute global structural metrics.

These are "image-level" features: they characterize the entire structure
rather than individual atoms. Includes:
- Radial Distribution Function (RDF)
- Pair Distribution Function (PDF / g(r))
- Crystallinity index (how ordered vs disordered)
- Density profile along each axis
"""

import numpy as np
from scipy.signal import find_peaks, peak_widths
from pymatgen.core import Structure


def compute_rdf(structure, r_max=10.0, n_bins=200):
    """
    Compute Radial Distribution Function (RDF) for a periodic structure.

    Uses a supercell approach to properly capture long-range order.
    """
    lattice = structure.lattice
    rep = []
    for i in range(3):
        n_rep = max(1, int(np.ceil(r_max / lattice.abc[i])) + 1)
        rep.append(n_rep)

    supercell = structure * rep
    n_atoms_unit = len(structure)

    all_coords = np.array([site.coords for site in supercell])
    central_coords = np.array([site.coords for site in structure])

    all_distances = []
    for i in range(n_atoms_unit):
        diffs = all_coords - central_coords[i]
        dists = np.linalg.norm(diffs, axis=1)
        dists = dists[dists > 0.01]
        dists = dists[dists < r_max]
        all_distances.extend(dists)

    all_distances = np.array(all_distances)

    dr = r_max / n_bins
    r_edges = np.linspace(0, r_max, n_bins + 1)
    r_centers = (r_edges[:-1] + r_edges[1:]) / 2

    rdf_counts, _ = np.histogram(all_distances, bins=r_edges)

    volume = structure.volume
    rho = n_atoms_unit / volume

    shell_volumes = 4 * np.pi * r_centers ** 2 * dr
    gr = rdf_counts / (n_atoms_unit * shell_volumes * rho)
    gr[0] = 0

    return {
        'r': r_centers,
        'rdf': rdf_counts,
        'gr': gr,
        'dr': dr,
        'rho': rho,
    }


def compute_partial_rdf(structure, r_max=10.0, n_bins=200):
    """
    Compute partial RDFs for each pair of species.
    """
    species_list = [site.specie.symbol for site in structure]
    unique_species = sorted(set(species_list))

    lattice = structure.lattice
    rep = []
    for i in range(3):
        n_rep = max(1, int(np.ceil(r_max / lattice.abc[i])) + 1)
        rep.append(n_rep)
    supercell = structure * rep
    n_atoms_unit = len(structure)

    # Get supercell coords and species
    super_coords = np.array([site.coords for site in supercell])
    super_species = [site.specie.symbol for site in supercell]
    central_coords = np.array([site.coords for site in structure])

    dr = r_max / n_bins
    r_edges = np.linspace(0, r_max, n_bins + 1)
    r_centers = (r_edges[:-1] + r_edges[1:]) / 2
    shell_volumes = 4 * np.pi * r_centers ** 2 * dr

    volume = structure.volume
    partial_rdfs = {}

    for sp1 in unique_species:
        indices1 = [i for i, s in enumerate(species_list) if s == sp1]
        n1 = len(indices1)
        for sp2 in unique_species:
            n2_total = sum(1 for s in super_species if s == sp2)
            rho_pair = n2_total / (volume * np.prod(rep))

            # For each sp1 atom in central cell, distances to all sp2 in supercell
            distances = []
            sp2_indices_super = [i for i, s in enumerate(super_species) if s == sp2]
            for idx in indices1:
                for j in sp2_indices_super:
                    d = np.linalg.norm(super_coords[j] - central_coords[idx])
                    if d > 0.01 and d < r_max:
                        distances.append(d)

            if not distances:
                continue

            counts, _ = np.histogram(distances, bins=r_edges)
            gr = counts / (n1 * rho_pair * shell_volumes)

            key = "%s-%s" % (sp1, sp2)
            partial_rdfs[key] = {
                'r': r_centers,
                'gr': gr,
                'counts': counts,
            }

    return partial_rdfs


def crystallinity_index_from_rdf(rdf_data):
    """
    Compute crystallinity metrics from g(r).

    Key insight: both crystalline and amorphous structures have peaks,
    but crystalline peaks are narrow (delta-like) while amorphous peaks are broad.
    We detect this by measuring FWHM / r_peak (width ratio).
    """
    r = rdf_data['r']
    gr = rdf_data['gr']
    dr = rdf_data['dr']

    # Find peaks in g(r)
    peaks, properties = find_peaks(gr, height=1.0, prominence=0.3, distance=int(0.5/dr))

    if len(peaks) == 0:
        return {
            'peak_count': 0,
            'peak_sharpness': 0,
            'peak_regularity': 0,
            'long_range_order': 0,
            'is_crystalline': False,
            'crystallinity_score': 0.0,
            'peak_width_ratio_mean': 0,
            'peak_width_ratio_std': 0,
        }

    peak_positions = r[peaks]
    peak_heights = gr[peaks]

    # Compute FWHM
    widths_samples, _, _, _ = peak_widths(gr, peaks, rel_height=0.5)
    widths_angstrom = widths_samples * dr
    width_ratios = widths_angstrom / peak_positions

    mean_width_ratio = np.mean(width_ratios)
    std_width_ratio = np.std(width_ratios)

    # Peak regularity
    if len(peak_positions) >= 2:
        spacings = np.diff(peak_positions)
        regularity = 1.0 - np.std(spacings) / max(np.mean(spacings), 0.01)
        regularity = max(regularity, 0)
    else:
        regularity = 0.5

    # Long-range order
    long_range_peaks = sum(1 for p in peak_positions if p > 5.0)
    total_peaks = len(peaks)
    long_range_order = long_range_peaks / max(total_peaks, 1)

    # Crystallinity score
    width_metric = max(0, 1.0 - mean_width_ratio / 0.3)
    crystallinity = (
        width_metric * 0.4 +
        regularity * 0.3 +
        long_range_order * 0.3
    )

    is_crystalline = crystallinity > 0.5 and mean_width_ratio < 0.15

    return {
        'peak_count': len(peaks),
        'peak_positions': peak_positions,
        'peak_heights': peak_heights,
        'peak_widths': widths_angstrom,
        'peak_width_ratios': width_ratios,
        'peak_sharpness': np.mean(peak_heights / widths_angstrom) if len(widths_angstrom) > 0 else 0,
        'peak_regularity': regularity,
        'long_range_order': long_range_order,
        'long_range_peaks': long_range_peaks,
        'crystallinity_score': crystallinity,
        'is_crystalline': is_crystalline,
        'peak_width_ratio_mean': mean_width_ratio,
        'peak_width_ratio_std': std_width_ratio,
    }


def density_profile(structure, axis=2, n_bins=50):
    """
    Compute atomic density along a given axis (0=x, 1=y, 2=z).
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
        cross_vec1, cross_vec2 = matrix[1], matrix[2]
    elif axis == 1:
        cross_vec1, cross_vec2 = matrix[0], matrix[2]
    else:
        cross_vec1, cross_vec2 = matrix[0], matrix[1]
    cross_area = np.linalg.norm(np.cross(cross_vec1, cross_vec2))

    counts, _ = np.histogram(positions, bins=bin_edges)
    density = counts / (bin_width * cross_area)

    unique_species = sorted(set(species))
    species_profiles = {}
    for sp in unique_species:
        sp_indices = [i for i, s in enumerate(species) if s == sp]
        sp_positions = positions[sp_indices]
        sp_counts, _ = np.histogram(sp_positions, bins=bin_edges)
        species_profiles[sp] = {
            'positions': bin_centers,
            'density': sp_counts / (bin_width * cross_area),
            'counts': sp_counts,
        }

    return {
        'positions': bin_centers,
        'total_density': density,
        'counts': counts,
        'species_profiles': species_profiles,
        'cell_length': cell_length,
    }


def compute_all_global_metrics(structure):
    """Compute all global metrics for a structure."""
    rdf = compute_rdf(structure, r_max=12.0, n_bins=300)
    partial_rdf = compute_partial_rdf(structure, r_max=12.0, n_bins=300)
    crystallinity = crystallinity_index_from_rdf(rdf)

    density_profiles = {}
    for axis in range(3):
        density_profiles[axis] = density_profile(structure, axis=axis)

    return {
        'rdf': rdf,
        'partial_rdf': partial_rdf,
        'crystallinity': crystallinity,
        'density_profiles': density_profiles,
        'n_atoms': len(structure),
        'volume': structure.volume,
        'density': structure.density,
        'composition': str(structure.composition),
    }


if __name__ == "__main__":
    from structure_loader import load_cif_directory

    from pathlib import Path
    project_root = Path(__file__).resolve().parent.parent
    cif_dir = str(project_root / "CIF" / "CIF")
    structures = load_cif_directory(cif_dir)

    test_names = ["diamond-Si", "amorphous-Si-mp-1245041",
                   "fcc-copper", "monoclinic-HfO2",
                   "amorphous-SiO2-mp-1244945", "3C-SiC"]

    for name in test_names:
        sd = structures[name]
        comp = str(sd.composition)
        print("\n=== %s (%s) ===" % (name, comp))

        metrics = compute_all_global_metrics(sd.structure)
        cryst = metrics['crystallinity']

        print("  Crystallinity score: %.3f" % cryst['crystallinity_score'])
        print("  Is crystalline: %s" % cryst['is_crystalline'])
        print("  Peak width ratio (mean): %.3f" % cryst['peak_width_ratio_mean'])
        print("  Peak width ratio (std): %.3f" % cryst['peak_width_ratio_std'])
        print("  Peak count: %d" % cryst['peak_count'])
        print("  Peak regularity: %.3f" % cryst['peak_regularity'])
        print("  Long-range order: %.2f" % cryst['long_range_order'])
        if len(cryst.get('peak_positions', [])) > 0:
            pp = cryst['peak_positions'][:8]
            wr = cryst['peak_width_ratios'][:8]
            print("  Peak positions: %s" % np.round(pp, 2))
            print("  Peak width ratios: %s" % np.round(wr, 3))
