"""
structure_segmenter.py — Segment structures into non-overlapping regions
based on chemical bonding topology (connected components in the bond graph).

A "region" is a maximal connected subgraph of the bond network where every
atom shares the same local chemical environment (fingerprint). Two regions
are distinct iff there is NO bond path connecting them, OR they are connected
but the chemical fingerprint changes across a phase boundary.

Algorithm:
  1. Build PBC-aware bond graph: atoms i,j bonded if distance < sum of
     covalent radii * 1.2 (or within adaptive_cutoff).
  2. Find connected components via Union-Find.
  3. Within each component, cluster atoms by chemical fingerprint
     (the set of elements in each atom's neighbor shell).
  4. For multi-fingerprint components, split along the bond graph:
     atoms with the same fingerprint that are bonded stay together;
     groups that are only connected via atoms of a DIFFERENT fingerprint
     become separate regions.
  5. Merge tiny regions (<2% of atoms) into their nearest larger neighbor.
"""

import numpy as np
from collections import defaultdict, Counter
from scipy.spatial.distance import cdist


COVALENT_RADII = {
    'H':0.31,'He':0.28,'Li':1.28,'Be':0.96,'B':0.84,'C':0.76,'N':0.71,'O':0.66,'F':0.57,
    'Ne':0.58,'Na':1.66,'Mg':1.41,'Al':1.21,'Si':1.11,'P':1.07,'S':1.05,'Cl':1.02,
    'Ar':1.06,'K':2.03,'Ca':1.76,'Sc':1.70,'Ti':1.60,'V':1.53,'Cr':1.39,'Mn':1.39,
    'Fe':1.32,'Co':1.26,'Ni':1.24,'Cu':1.32,'Zn':1.22,'Ga':1.22,'Ge':1.20,'As':1.19,
    'Se':1.20,'Br':1.20,'Kr':1.16,'Rb':2.20,'Sr':1.95,'Y':1.90,'Zr':1.75,'Nb':1.64,
    'Mo':1.54,'Tc':1.47,'Ru':1.46,'Rh':1.42,'Pd':1.39,'Ag':1.45,'Cd':1.44,'In':1.42,
    'Sn':1.39,'Sb':1.39,'Te':1.38,'I':1.39,'Xe':1.40,'Cs':2.44,'Ba':2.15,'La':2.07,
    'Hf':1.75,'Ta':1.70,'W':1.62,'Re':1.51,'Os':1.44,'Ir':1.41,'Pt':1.36,'Au':1.36,
    'Hg':1.32,'Tl':1.45,'Pb':1.46,'Bi':1.48,'Po':1.40,'Rn':1.50,
}


class UnionFind:
    __slots__ = ('parent', 'rank')
    def __init__(self, n):
        self.parent = list(range(n))
        self.rank = [0] * n

    def find(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return
        if self.rank[ra] < self.rank[rb]:
            ra, rb = rb, ra
        self.parent[rb] = ra
        if self.rank[ra] == self.rank[rb]:
            self.rank[ra] += 1


def _bond_cutoff(structure, default=3.0):
    """Bond detection cutoff: sum of covalent radii * 1.2, capped."""
    species = [site.specie.symbol for site in structure]
    pairs = {}
    for i in range(len(structure)):
        ri = COVALENT_RADII.get(species[i], 0.7)
        for j in range(i + 1, len(structure)):
            rj = COVALENT_RADII.get(species[j], 0.7)
            cutoff = (ri + rj) * 1.15
            pairs[(i, j)] = max(cutoff, 1.5)
            pairs[(j, i)] = max(cutoff, 1.5)
    return pairs


def _build_bond_graph(structure):
    """
    Build PBC-aware bond graph. Returns adjacency list.
    Uses pymatgen's get_all_neighbors for PBC handling, then filters
    by covalent-radius-based bond cutoff.
    """
    from structure_classifier import adaptive_cutoff
    bond_cut = adaptive_cutoff(structure)
    all_nbrs = structure.get_all_neighbors(bond_cut)

    n = len(structure)
    adjacency = [[] for _ in range(n)]

    for i, nbrs in enumerate(all_nbrs):
        for nbr in nbrs:
            j = nbr.index
            d = nbr.nn_distance
            if d > 0.01 and d < bond_cut:
                adjacency[i].append(j)

    return adjacency


def _connected_components(adjacency, n):
    """Union-Find connected components on adjacency graph."""
    uf = UnionFind(n)
    for i in range(n):
        for j in adjacency[i]:
            if i < j:
                uf.union(i, j)

    comp_map = defaultdict(list)
    for i in range(n):
        comp_map[uf.find(i)].append(i)

    return list(comp_map.values())


def _fingerprint(structure, cutoff=None):
    """Per-atom chemical fingerprint: frozenset of neighbor elements."""
    if cutoff is None:
        from structure_classifier import adaptive_cutoff
        cutoff = adaptive_cutoff(structure)
    all_nbrs = structure.get_all_neighbors(cutoff)
    fps = []
    for i, nbrs in enumerate(all_nbrs):
        el_set = frozenset(n.specie.symbol for n in nbrs)
        fps.append(el_set)
    return fps


def _fp_to_name(fp, structure, indices):
    """Fingerprint -> human-readable compound name, using stoichiometric counts."""
    els = sorted(fp)
    if not els:
        return 'unknown'

    if len(els) == 1:
        return els[0]

    # Count atoms to determine proper chemical formula
    count_by_el = Counter(structure[i].specie.symbol for i in indices)

    if len(els) == 2:
        # Determine cation (lower EN) and anion
        EN = {
            'Si':1.90,'O':3.44,'Hf':1.30,'Zr':1.33,'Ti':1.54,'Al':1.61,
            'Fe':1.83,'Mg':1.31,'Ca':1.00,'Cu':1.90,'Zn':1.65,'Sn':1.96,
            'Ge':2.01,'N':3.04,'C':2.55,'Ga':1.81,'As':2.18,'In':1.78,
            'P':2.19,'Ba':0.89,'Sr':0.95,'W':2.36,'Ta':1.50,'Co':1.88,
        }
        a, b = els
        if EN.get(a, 2.0) > EN.get(b, 2.0):
            a, b = b, a
        # Build stoichiometric formula: Ti14N14 → TiN
        ca = count_by_el.get(a, 0)
        cb = count_by_el.get(b, 0)
        if ca == 0 or cb == 0:
            compound = _infer_compound(a, b)
        else:
            # Reduce to simplest ratio
            import math
            g = math.gcd(ca, cb)
            sa = f"{a}{ca//g if ca//g > 1 else ''}"
            sb = f"{b}{cb//g if cb//g > 1 else ''}"
            compound = sa + sb
    elif len(els) == 3:
        sorted_by_count = sorted(count_by_el.keys(), key=lambda e: -count_by_el[e])
        compound = ''.join(sorted_by_count[:3])
    else:
        compound = '-'.join(els)

    return compound


def _infer_compound(cation, anion):
    """Map (cation, anion) to known compound name."""
    known = {
        ('Si','O'):'SiO2',('Ge','O'):'GeO2',('Ti','O'):'TiO2',
        ('Zr','O'):'ZrO2',('Hf','O'):'HfO2',('Al','O'):'Al2O3',
        ('Fe','O'):'Fe2O3',('Mg','O'):'MgO',('Ca','O'):'CaO',
        ('Cu','O'):'CuO',('Zn','O'):'ZnO',('Sn','O'):'SnO2',
        ('Ti','N'):'TiN',('Si','N'):'Si3N4',('Al','N'):'AlN',
        ('Ga','N'):'GaN',('Si','C'):'SiC',('Ga','As'):'GaAs',
        ('In','P'):'InP',('Ba','O'):'BaO',('Sr','O'):'SrO',
    }
    return known.get((cation, anion), f"{cation}{anion}")


def _spatial_gap_split(structure, min_gap=4.0):
    """
    Detect spatial gaps in the structure and split atoms into groups.

    For slab/heterojunction structures (common in semiconductor devices),
    there are often large gaps between different material layers. This
    function detects such gaps along each lattice direction and splits
    atoms into groups separated by those gaps.

    Args:
        structure: pymatgen Structure
        min_gap: minimum gap size in Angstroms to consider as a separation

    Returns:
        list of lists of atom indices, one per spatial group
    """
    n = len(structure)
    if n < 6:
        return [list(range(n))]

    lattice = structure.lattice

    # Check each lattice direction for gaps
    best_split = None
    best_gap_size = 0

    for dim in range(3):
        # Get fractional coordinates along this dimension
        frac = np.array([lattice.get_fractional_coords(site.coords)[dim] for site in structure])

        # Sort and find the largest gap between consecutive atoms
        sorted_frac = np.sort(frac)
        max_gap_frac = 0
        max_gap_i = 0

        for i in range(len(sorted_frac) - 1):
            # Only check INTERIOR gaps (not PBC wrap-around).
            # The wrap-around gap (sorted_frac[0] → sorted_frac[-1] through
            # the cell boundary) is an artifact of PBC and does not represent
            # a real physical split — it just means the atoms span nearly
            # the entire cell and vacuum sits at the boundary.
            gap = sorted_frac[i + 1] - sorted_frac[i]
            if gap > max_gap_frac:
                max_gap_frac = gap
                max_gap_i = i

        gap_angstrom = max_gap_frac * lattice.abc[dim]

        if gap_angstrom > min_gap and gap_angstrom > best_gap_size:
            # Split along this gap: atoms with frac <= sorted_frac[max_gap_i]
            # go to group A, the rest to group B
            group_a = []
            group_b = []
            for idx in range(n):
                if frac[idx] <= sorted_frac[max_gap_i] + 1e-10:
                    group_a.append(idx)
                else:
                    group_b.append(idx)

            if len(group_a) >= 3 and len(group_b) >= 3:
                best_split = [group_a, group_b]
                best_gap_size = gap_angstrom

    if best_split is not None:
        return best_split

    return [list(range(n))]


def segment_and_describe(structure, cutoff=None):
    """
    Segment a structure into non-overlapping regions using bond-graph
    connected components + chemical fingerprint clustering.

    Returns:
        dict with keys: regions, n_regions, cutoff
    """
    if cutoff is None:
        from structure_classifier import adaptive_cutoff
        cutoff = adaptive_cutoff(structure)

    n = len(structure)

    # Step 0: Spatial gap pre-segmentation (try/except for robustness)
    try:
        gap_groups = _spatial_gap_split(structure, min_gap=4.0)
    except Exception:
        gap_groups = [list(range(n))]

    # Step 1: Build bond graph and find connected components
    adjacency = _build_bond_graph(structure)
    components = _connected_components(adjacency, n)

    # Step 2: Per-atom chemical fingerprint
    fps = _fingerprint(structure, cutoff)

    # If spatial gap found more groups than bond-graph components,
    # use spatial groups instead (bond graph may connect across small gaps)
    if len(gap_groups) > len([c for c in components if len(c) >= 3]):
        components = gap_groups

    # Step 3: For each connected component, split by fingerprint
    # within the component's own bond subgraph
    regions = []

    for comp_indices in components:
        if len(comp_indices) < 3:
            continue  # too small, will be absorbed later

        comp_set = set(comp_indices)
        comp_list = sorted(comp_indices)

        # Remap indices to 0..m-1 for this component
        idx_to_local = {g: li for li, g in enumerate(comp_list)}
        m = len(comp_list)

        # Build subgraph adjacency only within this component
        sub_adj = [[] for _ in range(m)]
        for li, gi in enumerate(comp_list):
            for gj in adjacency[gi]:
                if gj in comp_set:
                    lj = idx_to_local[gj]
                    sub_adj[li].append(lj)

        # Group local indices by fingerprint
        fp_to_local = defaultdict(list)
        for li, gi in enumerate(comp_list):
            fp = fps[gi]
            fp_to_local[fp].append(li)

        # If all atoms in this component have the same fingerprint → one region
        if len(fp_to_local) == 1:
            fp = list(fp_to_local.keys())[0]
            name = _fp_to_name(fp, structure, comp_indices)
            regions.append({
                'compound': name,
                'indices': comp_indices,
                'n_atoms': len(comp_indices),
            })
            continue

        # Multiple fingerprints — two cases:
        # 1. COMPLEMENTARY fingerprints: atoms of each fingerprint are
        #    bonded to atoms of OTHER fingerprints, not their own.
        #    This is typical of ionic/covalent compounds (TiN: Ti sees {N},
        #    N sees {Ti}). Keep as one region.
        # 2. COMPOSITIONAL phases: atoms of fingerprint A form their own
        #    connected subgraph, separate from B. This is a real interface
        #    (e.g. Si sees {Si} and SiO2 sees {Si,O}). Split by fingerprint.

        # Detect if this is a complementary-fingerprint compound
        # For each fingerprint, check what fingerprints its atoms bond to
        fp_counts = Counter(fps[gi] for gi in comp_indices)
        total_in_comp = len(comp_indices)
        dominant_fp, dominant_count = fp_counts.most_common(1)[0]

        if dominant_count / total_in_comp > 0.85:
            # One fingerprint dominates → single region
            name = _fp_to_name(dominant_fp, structure, comp_indices)
            regions.append({
                'compound': name,
                'indices': comp_indices,
                'n_atoms': len(comp_indices),
            })
            continue

        # Check complementarity: for each fingerprint, how many bonds
        # go to atoms of the SAME fingerprint vs OTHER fingerprints?
        # A complementary compound like TiN has Ti→{N} and N→{Ti}:
        # each fingerprint's atoms primarily bond to OTHER fingerprints.
        # We use a generous threshold (0.35) because amorphous structures
        # can have some same-fingerprint bonds (e.g., O-O in a-HfO2).
        fp_list = list(fp_to_local.keys())
        complementary = True
        for fp in fp_list:
            same_fp_bonds = 0
            other_fp_bonds = 0
            fp_set = set(fp_to_local[fp])
            for li in fp_to_local[fp]:
                for lj in sub_adj[li]:
                    if lj in fp_set:
                        same_fp_bonds += 1
                    else:
                        other_fp_bonds += 1
            total_bonds = same_fp_bonds + other_fp_bonds
            # If this fingerprint has mostly same-fp bonds,
            # it's a compositional phase, not complementary
            if total_bonds > 0 and same_fp_bonds > 0.35 * total_bonds:
                complementary = False
                break

        if complementary:
            # All fingerprints are bonded to other fingerprints only.
            # This is a single compound (ionic/covalent).
            # Use the union of all element sets as compound name
            all_elements = set()
            for fp in fp_list:
                all_elements.update(fp)
            name = _fp_to_name(frozenset(all_elements), structure, comp_indices)
            regions.append({
                'compound': name,
                'indices': comp_indices,
                'n_atoms': len(comp_indices),
            })
            continue

        # Non-complementary: true compositional phases.
        # Split by fingerprint into sub-regions.
        for fp, local_indices in fp_to_local.items():
            if len(local_indices) < 3:
                continue
            local_set = set(local_indices)
            # Build subgraph restricted to this fingerprint
            sub_local_adj = [[] for _ in range(m)]
            for li in local_indices:
                for lj in sub_adj[li]:
                    if lj in local_set:
                        sub_local_adj[li].append(lj)

            sub_comps = _connected_components_restricted(
                sub_local_adj, local_indices, len(comp_list))

            for sub in sub_comps:
                global_sub = [comp_list[li] for li in sub]
                if len(global_sub) < 3:
                    continue
                name = _fp_to_name(fp, structure, global_sub)
                regions.append({
                    'compound': name,
                    'indices': global_sub,
                    'n_atoms': len(global_sub),
                })

    # Step 4: Merge sub-regions of the same compound that ARE connected
    # via other atoms in the original bond graph. This handles cases like
    # Pt-C structures where C cylinder and C cap are separate sub-components
    # of the {C} fingerprint (only connected through Pt atoms).
    regions = _merge_same_compound_via_bond_graph(structure, regions, adjacency)

    # Step 4.5: Merge complementary regions that were split by fingerprint
    # but actually form one compound (e.g., Hf fp={O} and O fp={Hf} in HfO2)
    regions = _merge_bonded_complementary_regions(structure, regions, adjacency)

    # Step 5: Merge tiny regions (< 2.5% of atoms) into nearest large neighbor
    regions = _merge_tiny_regions(structure, regions, cutoff)

    # Step 6: Merge adjacent regions with same compound name
    regions = _merge_same_compound_adjacent(structure, regions, cutoff)

    # Step 6: Sort by size
    regions.sort(key=lambda r: -r['n_atoms'])

    # Step 7: Enrich with stats
    _enrich_regions(structure, regions, cutoff)

    # Handle edge case: zero regions for highly-fragmented structures
    if not regions:
        # Fallback: everything as one region
        regions = [{
            'compound': _fp_to_name(frozenset({site.specie.symbol for site in structure}), structure, list(range(n))),
            'indices': list(range(n)),
            'n_atoms': n,
        }]
        _enrich_regions(structure, regions, cutoff)

    return {
        'regions': regions,
        'n_regions': len(regions),
        'cutoff': cutoff,
    }


def _connected_components_restricted(adjacency, allowed_indices, total_nodes):
    """Union-Find on subgraph restricted to allowed_indices."""
    allowed_set = set(allowed_indices)
    uf = UnionFind(total_nodes)
    for i in allowed_indices:
        for j in adjacency[i]:
            if j in allowed_set and i < j:
                uf.union(i, j)

    comp_map = defaultdict(list)
    for i in allowed_indices:
        comp_map[uf.find(i)].append(i)

    return list(comp_map.values())



def _merge_bonded_complementary_regions(structure, regions, adjacency):
    """Merge regions that are bonded to each other and have complementary
    compositions (e.g., a 'Hf' region and an 'O' region that together form HfO2).

    This handles cases where the fingerprint-based split created separate
    regions for cation and anion sublattices of the same compound.
    """
    if len(regions) <= 1:
        return regions

    # Compute element composition for each region
    region_elements = []
    for r in regions:
        els = set(structure[i].specie.symbol for i in r['indices'])
        region_elements.append(els)

    merged = []
    used = set()

    for i, r1 in enumerate(regions):
        if i in used:
            continue
        combined_indices = list(r1['indices'])
        combined_elements = set(region_elements[i])

        for j, r2 in enumerate(regions):
            if j <= i or j in used:
                continue

            # Check if r1 and r2 are bonded (share bond edges)
            connected = False
            r2_set = set(r2['indices'][:200])
            for idx in r1['indices'][:200]:
                for nbr in adjacency[idx][:20]:
                    if nbr in r2_set:
                        connected = True
                        break
                if connected:
                    break

            if not connected:
                continue

            # Check if combining the elements forms a known compound
            combined_els = combined_elements | region_elements[j]
            if _is_known_compound(combined_els):
                combined_indices.extend(r2['indices'])
                combined_elements = combined_els
                used.add(j)

        # Determine compound name from the combined element set
        name = _fp_to_name(frozenset(combined_elements), structure, combined_indices)
        merged.append({
            'compound': name,
            'indices': combined_indices,
            'n_atoms': len(combined_indices),
        })
        used.add(i)

    for i, r in enumerate(regions):
        if i not in used:
            merged.append(dict(r))

    return merged


def _is_known_compound(elements):
    """Check if a set of elements forms a known binary/ternary compound."""
    known_pairs = {
        frozenset({'Ti', 'N'}), frozenset({'Si', 'O'}), frozenset({'Hf', 'O'}),
        frozenset({'Zr', 'O'}), frozenset({'Al', 'O'}), frozenset({'Ti', 'O'}),
        frozenset({'Si', 'N'}), frozenset({'Al', 'N'}), frozenset({'Ga', 'N'}),
        frozenset({'Si', 'C'}), frozenset({'Ga', 'As'}), frozenset({'In', 'P'}),
        frozenset({'Cu', 'O'}), frozenset({'Fe', 'O'}), frozenset({'Mg', 'O'}),
        frozenset({'Ca', 'O'}), frozenset({'Zn', 'O'}), frozenset({'Sn', 'O'}),
        frozenset({'W', 'N'}), frozenset({'Ta', 'N'}),
    }
    if len(elements) == 2 and frozenset(elements) in known_pairs:
        return True
    return False


def _merge_same_compound_via_bond_graph(structure, regions, adjacency):
    """Merge regions with the same compound name if there exists a bond path
    between them in the original bond graph (even through atoms of other
    compounds). This is essential for structures where e.g. the C cylinder
    and C cap are separate fingerprint sub-components but are topologically
    connected through Pt atoms in the full bond graph."""
    if len(regions) <= 1:
        return regions

    merged = []
    used = set()

    for i, r1 in enumerate(regions):
        if i in used:
            continue
        combined_indices = list(r1['indices'])
        combined_set = set(combined_indices)
        for j, r2 in enumerate(regions):
            if j <= i or j in used:
                continue
            if r1.get('compound') != r2.get('compound'):
                continue
            # Check if there's any bond edge connecting r1 and r2
            connected = False
            for idx in r2['indices'][:50]:
                for nbr in adjacency[idx][:20]:
                    if nbr in combined_set:
                        connected = True
                        break
                if connected:
                    break
            if connected:
                combined_indices.extend(r2['indices'])
                combined_set = set(combined_indices)
                used.add(j)

        merged.append({
            'compound': r1.get('compound', 'unknown'),
            'indices': combined_indices,
            'n_atoms': len(combined_indices),
        })
        used.add(i)

    for i, r in enumerate(regions):
        if i not in used:
            merged.append(dict(r))

    return merged


def _merge_tiny_regions(structure, regions, cutoff):
    """Merge regions with < 2.5% of total atoms into nearest large neighbor."""
    if len(regions) <= 1:
        return regions

    total = sum(r['n_atoms'] for r in regions)
    if total == 0:
        return regions

    MIN_FRAC = 0.015
    MIN_ABS = 5

    large = [r for r in regions if r['n_atoms'] > max(MIN_ABS, total * MIN_FRAC)]
    small = [r for r in regions if r not in large]

    if not large:
        return regions

    for sr in small:
        # Find nearest large region
        sr_coords = np.array([structure[i].coords for i in sr['indices']])
        best_target = None
        best_dist = float('inf')

        for lr in large:
            lr_coords = np.array([structure[i].coords for i in lr['indices'][:200]])
            d = cdist(sr_coords, lr_coords).min(axis=1).mean()
            if d < best_dist:
                best_dist = d
                best_target = lr

        if best_target is not None and best_dist < cutoff * 10:
            best_target['indices'].extend(sr['indices'])
            best_target['n_atoms'] = len(best_target['indices'])
        else:
            large.append(sr)  # keep it

    return large


def _merge_same_compound_adjacent(structure, regions, cutoff):
    """Merge regions with same compound name that share bond edges."""
    if len(regions) <= 1:
        return regions

    adjacency = _build_bond_graph(structure)
    merged = []
    used = set()

    for i, r1 in enumerate(regions):
        if i in used:
            continue
        combined = list(r1['indices'])
        combined_set = set(combined)

        for j, r2 in enumerate(regions):
            if j <= i or j in used:
                continue
            if r1.get('compound') != r2.get('compound'):
                continue

            # Check if r1 and r2 share a bond edge
            connected = False
            for idx in r2['indices'][:100]:
                for nbr in adjacency[idx][:10]:
                    if nbr in combined_set:
                        connected = True
                        break
                if connected:
                    break

            if connected:
                combined.extend(r2['indices'])
                combined_set = set(combined)
                used.add(j)

        merged.append({
            'compound': r1.get('compound', 'unknown'),
            'indices': combined,
            'n_atoms': len(combined),
        })
        used.add(i)

    for i, r in enumerate(regions):
        if i not in used:
            merged.append(dict(r))

    return merged


def _enrich_regions(structure, regions, cutoff):
    """Add shape, composition, CN stats to each region."""
    from shape_recognizer import compute_shape_descriptor, classify_shape

    all_nbrs = structure.get_all_neighbors(cutoff)

    for region in regions:
        indices = region['indices']
        coords = np.array([structure[i].coords for i in indices])

        if len(coords) >= 4:
            region['shape'] = classify_shape(compute_shape_descriptor(coords))
        else:
            region['shape'] = 'point'

        species = [structure[i].specie.symbol for i in indices]
        comp = defaultdict(int)
        for s in species:
            comp[s] += 1
        region['composition'] = dict(sorted(comp.items()))

        cn_vals = [len(all_nbrs[i]) for i in indices]
        region['cn_mean'] = float(np.mean(cn_vals)) if cn_vals else 0
        region['cn_std'] = float(np.std(cn_vals)) if cn_vals else 0

        if region['cn_std'] < 0.3:
            region['crystallinity'] = 'crystalline'
        elif region['cn_std'] > 0.7:
            region['crystallinity'] = 'amorphous'
        else:
            region['crystallinity'] = 'disordered'


# ---- Legacy API (called by api.py) ----

def label_atoms(structure, cutoff=None):
    """Legacy: return per-atom labels from fingerprint."""
    if cutoff is None:
        from structure_classifier import adaptive_cutoff
        cutoff = adaptive_cutoff(structure)
    fps = _fingerprint(structure, cutoff)
    return [_fp_to_name(fp, structure, [i]) for i, fp in enumerate(fps)]


def segment_by_local_env(structure, cutoff=None):
    """Legacy: group by (element, neighbor_elements)."""
    if cutoff is None:
        from structure_classifier import adaptive_cutoff
        cutoff = adaptive_cutoff(structure)
    all_nbrs = structure.get_all_neighbors(cutoff)
    groups = defaultdict(list)
    for i, site in enumerate(structure):
        key = (site.specie.symbol, frozenset(n.specie.symbol for n in all_nbrs[i]))
        groups[key].append(i)
    result = {}
    for (sp, nbr_set), indices in sorted(groups.items(), key=lambda x: (x[0][0], -len(x[1]))):
        key_str = f"{sp}_({','.join(sorted(nbr_set)) if nbr_set else 'vacuum'})"
        result[key_str] = {'indices': indices, 'element': sp, 'neighbor_set': nbr_set, 'n_atoms': len(indices)}
    return result


ELECTRONEGATIVITY = {
    'H':2.20,'Li':0.98,'Be':1.57,'B':2.04,'C':2.55,'N':3.04,'O':3.44,'F':3.98,
    'Na':0.93,'Mg':1.31,'Al':1.61,'Si':1.90,'P':2.19,'S':2.58,'Cl':3.16,
    'K':0.82,'Ca':1.00,'Sc':1.36,'Ti':1.54,'V':1.63,'Cr':1.66,'Mn':1.55,
    'Fe':1.83,'Co':1.88,'Ni':1.91,'Cu':1.90,'Zn':1.65,'Ga':1.81,'Ge':2.01,
    'As':2.18,'Se':2.55,'Br':2.96,'Rb':0.82,'Sr':0.95,'Y':1.22,'Zr':1.33,
    'Nb':1.60,'Mo':2.16,'Ru':2.20,'Rh':2.28,'Pd':2.20,'Ag':1.93,'Cd':1.69,
    'In':1.78,'Sn':1.96,'Sb':2.05,'Te':2.10,'I':2.66,'Cs':0.79,'Ba':0.89,
    'La':1.10,'Hf':1.30,'Ta':1.50,'W':2.36,'Re':1.90,'Os':2.20,'Ir':2.20,
    'Pt':2.28,'Au':2.54,'Hg':2.00,'Tl':1.62,'Pb':2.33,'Bi':2.02,
}


def infer_bonding_type_en(structure, cutoff=None):
    """Infer bonding type from electronegativity differences."""
    if cutoff is None:
        from structure_classifier import adaptive_cutoff
        cutoff = adaptive_cutoff(structure)
    all_nbrs = structure.get_all_neighbors(cutoff)
    species_list = [site.specie.symbol for site in structure]
    en_diffs = []
    for i, site in enumerate(structure):
        en_i = ELECTRONEGATIVITY.get(site.specie.symbol, 2.0)
        for n in all_nbrs[i]:
            en_diffs.append(abs(en_i - ELECTRONEGATIVITY.get(n.specie.symbol, 2.0)))
    if not en_diffs:
        return "unknown"
    mean_diff = np.mean(en_diffs)
    unique = set(species_list)
    if len(unique) == 1:
        sp = list(unique)[0]
        metals = {"Cu","W","Fe","Ni","Au","Ag","Al","Pt","Pd","Ti","Zr","Hf","V","Nb","Ta","Cr","Mo","Co"}
        return "metallic" if sp in metals else "covalent"
    if mean_diff > 1.7: return "ionic"
    if mean_diff > 1.0: return "polar_covalent"
    if mean_diff > 0.5:
        metals = {"Cu","W","Fe","Ni","Au","Ag","Al","Pt","Pd","Ti","Zr","Hf","V","Nb","Ta","Cr","Mo","Co"}
        return "metallic" if unique.issubset(metals) else "polar_covalent"
    return "covalent"
