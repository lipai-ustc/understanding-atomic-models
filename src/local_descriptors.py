"""
local_descriptors.py — Compute local structural descriptors for each atom.

Analogous to "pixels" in CNN: these are the low-level features that each
atom "sees" in its neighborhood. Includes:
- Coordination number (with different cutoff strategies)
- Bond length statistics (mean, std, min, max)
- Bond angle statistics (mean, std)
- Local order parameters (stealthy, tetrahedral, octahedral)
"""

import numpy as np
from scipy.spatial.distance import cdist
from pymatgen.core import Structure


def get_neighbors(structure: Structure, cutoff: float = 3.5):
    """
    For each atom, find neighbors within cutoff distance, respecting PBC.

    Returns dict: atom_idx -> list of (neighbor_idx, distance, vector)
    """
    # Use pymatgen's get_neighbors to handle PBC properly
    all_neighbors = structure.get_all_neighbors(cutoff)

    result = {}
    for i, neighbors in enumerate(all_neighbors):
        result[i] = [(n.index, n.nn_distance, np.array(n.coords - structure[i].coords))
                     for n in neighbors]
    return result


def coordination_number(neighbors_dict: dict) -> dict:
    """Return dict: atom_idx -> coordination number."""
    return {i: len(nbrs) for i, nbrs in neighbors_dict.items()}


def bond_length_stats(neighbors_dict: dict) -> dict:
    """
    Return per-atom bond length statistics.

    For each atom, returns dict with: mean, std, min, max, all_distances
    """
    stats = {}
    for i, nbrs in neighbors_dict.items():
        if nbrs:
            distances = [d for _, d, _ in nbrs]
            stats[i] = {
                'mean': np.mean(distances),
                'std': np.std(distances),
                'min': np.min(distances),
                'max': np.max(distances),
                'all': distances,
            }
        else:
            stats[i] = {'mean': 0, 'std': 0, 'min': 0, 'max': 0, 'all': []}
    return stats


def bond_angle_stats(neighbors_dict: dict) -> dict:
    """
    Compute bond angle statistics for each atom.

    For atom i with neighbors j1, j2, ..., computes all angles
    (j_k - i - j_l) and returns mean, std.
    """
    stats = {}
    for i, nbrs in neighbors_dict.items():
        if len(nbrs) >= 2:
            vectors = np.array([vec for _, _, vec in nbrs])
            # Normalize
            norms = np.linalg.norm(vectors, axis=1, keepdims=True)
            norms = np.where(norms > 0, norms, 1)
            unit_vecs = vectors / norms

            # Compute all pairwise angles
            angles = []
            for j in range(len(unit_vecs)):
                for k in range(j + 1, len(unit_vecs)):
                    cos_angle = np.clip(np.dot(unit_vecs[j], unit_vecs[k]), -1, 1)
                    angle_deg = np.degrees(np.arccos(cos_angle))
                    angles.append(angle_deg)

            stats[i] = {
                'mean': np.mean(angles),
                'std': np.std(angles),
                'count': len(angles),
                'all': angles,
            }
        else:
            stats[i] = {'mean': 0, 'std': 0, 'count': 0, 'all': []}
    return stats


def tetrahedral_order_parameter(neighbors_dict: dict) -> dict:
    """
    Compute tetrahedral order parameter q_tet for each atom.

    q_tet = 1 - (3/8) * sum_{j<k} [(cos(theta_jk) + 1/3)^2]

    For perfect tetrahedral coordination: q_tet = 1
    For random angles: q_tet ≈ 0
    """
    q_tet = {}
    for i, nbrs in neighbors_dict.items():
        if len(nbrs) < 4:
            q_tet[i] = 0.0
            continue

        vectors = np.array([vec for _, _, vec in nbrs])
        norms = np.linalg.norm(vectors, axis=1, keepdims=True)
        norms = np.where(norms > 0, norms, 1)
        unit_vecs = vectors / norms

        sum_val = 0.0
        count = 0
        for j in range(len(unit_vecs)):
            for k in range(j + 1, len(unit_vecs)):
                cos_angle = np.dot(unit_vecs[j], unit_vecs[k])
                sum_val += (cos_angle + 1.0 / 3.0) ** 2
                count += 1

        q_tet[i] = 1.0 - (3.0 / 8.0) * sum_val / max(count, 1)

    return q_tet


def octahedral_order_parameter(neighbors_dict: dict) -> dict:
    """
    Compute octahedral order parameter q_oct for each atom.

    In a perfect octahedral environment, opposite neighbors are antiparallel
    (cos theta = -1). q_oct measures how close to this ideal the arrangement is.

    Uses globally-sorted pairing: all candidate pairs are sorted by dot product
    (closest to -1 first), then greedily selected to avoid order-dependent
    suboptimal pairings.
    """
    q_oct = {}
    for i, nbrs in neighbors_dict.items():
        if len(nbrs) < 6:
            q_oct[i] = 0.0
            continue

        vectors = np.array([vec for _, _, vec in nbrs])
        norms = np.linalg.norm(vectors, axis=1, keepdims=True)
        norms = np.where(norms > 0, norms, 1)
        unit_vecs = vectors / norms

        # Compute dot products between all pairs
        n = len(unit_vecs)
        dot_matrix = np.dot(unit_vecs, unit_vecs.T)

        # Collect all candidate pairs, sorted by dot (most antiparallel first)
        candidates = []
        for j in range(n):
            for k in range(j + 1, n):
                candidates.append((dot_matrix[j, k], j, k))
        candidates.sort()  # ascending: most negative (antiparallel) first

        # Greedily select best pairs from globally-sorted candidates
        paired = set()
        antiparallel_scores = []
        for dot, j, k in candidates:
            if j in paired or k in paired:
                continue
            paired.add(j)
            paired.add(k)
            antiparallel_scores.append(abs(dot + 1))  # 0 for perfect antiparallel
            if len(antiparallel_scores) >= 3:
                break

        if antiparallel_scores:
            q_oct[i] = 1.0 - np.mean(antiparallel_scores)
        else:
            q_oct[i] = 0.0

    return q_oct


def compute_all_local_descriptors(structure: Structure,
                                   cutoffs: list[float] = None) -> dict:
    """
    Compute all local descriptors for a structure at multiple cutoffs.

    Returns nested dict: cutoff -> descriptor_name -> {atom_idx: value}
    """
    if cutoffs is None:
        cutoffs = [2.8, 3.0, 3.2, 3.5]

    results = {}
    for cutoff in cutoffs:
        nbrs = get_neighbors(structure, cutoff)
        results[cutoff] = {
            'coordination': coordination_number(nbrs),
            'bond_lengths': bond_length_stats(nbrs),
            'bond_angles': bond_angle_stats(nbrs),
            'q_tet': tetrahedral_order_parameter(nbrs),
            'q_oct': octahedral_order_parameter(nbrs),
        }

    return results


def summarize_local_descriptors(descriptors: dict) -> dict:
    """
    Summarize local descriptors across all atoms — produce global statistics
    from per-atom data. This gives us "image-level" features.

    Returns dict with means, stds, and histograms of each descriptor.
    """
    summary = {}
    for cutoff, desc in descriptors.items():
        # Coordination number statistics
        cn_values = list(desc['coordination'].values())
        summary[f'cn_mean_{cutoff}'] = np.mean(cn_values)
        summary[f'cn_std_{cutoff}'] = np.std(cn_values)
        summary[f'cn_min_{cutoff}'] = np.min(cn_values)
        summary[f'cn_max_{cutoff}'] = np.max(cn_values)

        # Bond length statistics (mean of means, std of stds)
        bl_means = [v['mean'] for v in desc['bond_lengths'].values() if v['mean'] > 0]
        bl_stds = [v['std'] for v in desc['bond_lengths'].values() if v['std'] > 0]
        if bl_means:
            summary[f'bl_mean_{cutoff}'] = np.mean(bl_means)
            summary[f'bl_std_across_atoms_{cutoff}'] = np.std(bl_means)
            summary[f'bl_std_mean_{cutoff}'] = np.mean(bl_stds) if bl_stds else 0
        else:
            summary[f'bl_mean_{cutoff}'] = 0
            summary[f'bl_std_across_atoms_{cutoff}'] = 0
            summary[f'bl_std_mean_{cutoff}'] = 0

        # Bond angle statistics
        ba_means = [v['mean'] for v in desc['bond_angles'].values() if v['count'] > 0]
        ba_stds = [v['std'] for v in desc['bond_angles'].values() if v['count'] > 0]
        if ba_means:
            summary[f'ba_mean_{cutoff}'] = np.mean(ba_means)
            summary[f'ba_std_across_atoms_{cutoff}'] = np.std(ba_means)
            summary[f'ba_std_mean_{cutoff}'] = np.mean(ba_stds) if ba_stds else 0
        else:
            summary[f'ba_mean_{cutoff}'] = 0
            summary[f'ba_std_across_atoms_{cutoff}'] = 0
            summary[f'ba_std_mean_{cutoff}'] = 0

        # Order parameters
        q_tet_values = list(desc['q_tet'].values())
        q_oct_values = list(desc['q_oct'].values())
        summary[f'q_tet_mean_{cutoff}'] = np.mean(q_tet_values)
        summary[f'q_tet_std_{cutoff}'] = np.std(q_tet_values)
        summary[f'q_oct_mean_{cutoff}'] = np.mean(q_oct_values)
        summary[f'q_oct_std_{cutoff}'] = np.std(q_oct_values)

    return summary


if __name__ == "__main__":
    from structure_loader import load_cif_directory

    from pathlib import Path
    project_root = Path(__file__).resolve().parent.parent
    cif_dir = str(project_root / "CIF" / "CIF")
    structures = load_cif_directory(cif_dir)

    # Test on a crystal and an amorphous structure
    test_names = ["diamond-Si", "amorphous-Si-mp-1245041", "fcc-copper", "rock-salt-TiN"]
    for name in test_names:
        sd = structures[name]
        print(f"\n=== {name} ({sd.composition}) ===")

        # Use element-specific cutoffs
        desc = compute_all_local_descriptors(sd.structure, cutoffs=[3.0])
        summary = summarize_local_descriptors(desc)

        for key, val in sorted(summary.items()):
            if val != 0:
                print(f"  {key}: {val:.4f}")

        # Show per-atom coordination numbers for a few atoms
        cn = desc[3.0]['coordination']
        cn_values = list(cn.values())
        print(f"  Coordination numbers: mean={np.mean(cn_values):.1f}, "
              f"std={np.std(cn_values):.2f}, "
              f"distribution={dict(sorted([(v, cn_values.count(v)) for v in set(cn_values)]))}")
