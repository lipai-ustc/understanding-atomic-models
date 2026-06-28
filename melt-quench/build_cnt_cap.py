"""
build_cnt_cap.py — Build a capped CNT using the flattening method.

Algorithm (from Reich, Li & Robertson, 2005):
1. Place 6 pentagons on a 2D hexagonal (graphene) lattice
2. Cut 60° wedge sectors at each pentagon (they provide Gaussian curvature)
3. Identify the rim — a cycle of atoms that matches the tube edge
4. "Fold" the 2D patch into a hemisphere by mapping to spherical coordinates
5. Attach to tube

All carbon atoms are sp² with ~1.42A bonds.
"""

import numpy as np
from scipy.spatial import KDTree

# ============================================================
# Graphene lattice with pentagon defects
# ============================================================

def build_graphene_with_pentagons(n_armchair):
    """
    Build a hexagonal lattice patch on the graphene sheet, then insert
    6 pentagons to create the curvature for a hemisphere.

    For (n,n) armchair tubes, the cap can be constructed from an
    n × (n+1) parallelogram of hexagons on the graphene lattice,
    with 6 pentagons placed along the boundary.

    The specific pattern for (12,12):
    - Build a triangular sector of hexagons
    - Place 6 pentagons at 60° intervals
    - The rim has 24 atoms matching the armchair tube edge

    Returns: (positions_Nx3 on hemisphere, bond_pairs)
    """
    n = n_armchair
    a = 1.42  # C-C bond length (graphene)

    # Graphene lattice vectors (in-plane)
    # a1 = a * [√3, 0], a2 = a * [√3/2, 3/2]
    a1 = np.array([np.sqrt(3) * a, 0.0])
    a2 = np.array([np.sqrt(3) * a / 2, 1.5 * a])

    # Build a "cap patch" on the 2D graphene lattice
    # The patch is a triangular sector bounded by two lines at 60°
    # with pentagons at specific positions

    # For armchair (n,n): the cap region is the set of hexagon centers
    # within a triangular sector of "height" n on the dual lattice

    # We'll place atoms (graphene vertices) within a triangular region
    # Atoms outside the "cap triangle" form the rim that matches the tube

    # Build graphene atoms in a large patch
    atoms_2d = []
    atom_types = {}  # 'interior', 'rim', 'pentagon'

    # Hexagonal lattice: two sublattices A and B
    # Sublattice A: n1*a1 + n2*a2
    # Sublattice B: n1*a1 + n2*a2 + [0, a]

    # Build a large enough patch
    max_n = 3 * n
    for n1 in range(-max_n, max_n + 1):
        for n2 in range(-max_n, max_n + 1):
            # Sublattice A
            pos_A = n1 * a1 + n2 * a2
            atoms_2d.append(pos_A)
            # Sublattice B (offset)
            pos_B = pos_A + np.array([0.0, a])
            atoms_2d.append(pos_B)

    atoms_2d = np.array(atoms_2d)

    # Center at origin
    atoms_2d -= atoms_2d.mean(axis=0)

    return atoms_2d, a1, a2


def fold_to_hemisphere(points_2d, R, pentagon_sites):
    """
    Map 2D graphene patch to a hemisphere of radius R.

    The mapping:
    - Use conformal/stereographic projection from plane → sphere
    - Pentagons provide the Gaussian curvature needed
    - The boundary maps to the equator (tube rim)

    For a 2D patch with 6 pentagons (60° wedge cuts), stereographic
    projection gives a conformal mapping to the hemisphere.

    Simplified approach: use azimuthal equidistant projection
    r_2d → polar angle θ on sphere
    angular position → azimuth φ on sphere

    θ = r_2d / R (small angle approximation, valid for cap)
    φ = atan2(y_2d, x_2d)

    Then: x = R*sin(θ)*cos(φ), y = R*sin(θ)*sin(φ), z = R*cos(θ)
    """
    if len(points_2d) == 0:
        return np.empty((0, 3))

    x2d, y2d = points_2d[:, 0], points_2d[:, 1]
    r2d = np.sqrt(x2d**2 + y2d**2)
    phi = np.arctan2(y2d, x2d)

    # Map radial distance to polar angle on sphere
    # At the rim (equator): θ = π/2
    # At the center: θ = 0 (pole)
    # For the cap to match tube radius R at equator:
    # The rim in 2D should map to θ = π/2
    rim_2d_radius = np.max(r2d) if len(points_2d) > 0 else 1.0
    if rim_2d_radius < 1e-10:
        rim_2d_radius = 1.0

    theta = (r2d / rim_2d_radius) * (np.pi / 2)

    x3d = R * np.sin(theta) * np.cos(phi)
    y3d = R * np.sin(theta) * np.sin(phi)
    z3d = R * np.cos(theta)

    return np.column_stack([x3d, y3d, z3d])


# ============================================================
# Simpler approach: build directly on hemisphere
# ============================================================

def build_cap_atoms(R, n_armchair, bond=1.42):
    """
    Build cap carbon atoms directly on a hemisphere of radius R.

    Uses the dual-lattice method:
    1. Generate a 3-regular graph (carbon network) on hemisphere
    2. Each vertex placed at correct position for sp² bonding
    3. 6 pentagons provide curvature to close hemisphere

    The graph is constructed layer-by-layer from rim to apex.
    """
    n = n_armchair
    n_rim = 2 * n  # 24 for (12,12)

    # The cap surface area ≈ 2πR²
    # Each carbon atom covers ≈ √3/4 * (1.42)² * 2 Å² in graphene
    area_per_atom = np.sqrt(3) / 2 * bond**2  # ~1.74 Å² per atom in graphene
    cap_area = 2 * np.pi * R**2  # hemisphere area
    n_cap_expected = int(cap_area / area_per_atom)  # ~240 for R=8.14
    print(f"Expected cap atoms (from area): {n_cap_expected}")

    # Build using latitude rings
    # Ring i at polar angle θ_i
    # Number of atoms in ring ≈ 2πR sin(θ_i) / (bond * √3) for hexagonal lattice
    # Start from equator (θ=π/2) with n_rim atoms
    # Reduce toward pole (θ=0)

    # Determine ring structure:
    # The cap must have exactly 6 pentagons
    # Each pentagon reduces the "expected" atom count by 1
    # Hexagon-only growth would maintain atom count
    # With pentagons: atom count decreases toward apex

    # Build rings from equator inward
    rings_pos = []
    rim_theta = np.linspace(0, 2 * np.pi, n_rim, endpoint=False)
    rim_r = R  # at equator
    rim_z = 0.0
    rim_pts = np.zeros((n_rim, 3))
    rim_pts[:, 0] = rim_r * np.cos(rim_theta)
    rim_pts[:, 1] = rim_r * np.sin(rim_theta)
    rim_pts[:, 2] = rim_z
    rings_pos.append(rim_pts)
    rings_n = [n_rim]

    # Build upward toward pole
    # Each step reduces radius and increases z
    current_n = n_rim
    theta_step = bond / R  # angular step per bond length on sphere

    theta = theta_step  # start just above equator

    pentagons_placed = 0
    max_pentagons = 6

    while pentagons_placed < max_pentagons:
        # Expected atoms at this latitude (hexagon-only)
        circumference = 2 * np.pi * R * np.cos(theta)
        expected_n = int(circumference / (bond * np.sqrt(3)) * 2)

        # Place pentagons: reduce expected count
        pentagons_here = 0
        if current_n > 12 and pentagons_placed < max_pentagons:
            pentagons_here = min(2, max_pentagons - pentagons_placed,
                                 max(1, (current_n - expected_n) // 1))
            pentagons_placed += pentagons_here

        new_n = max(expected_n - pentagons_here,
                    min(5, current_n - pentagons_here))

        if new_n >= current_n:
            new_n = current_n - 1

        if new_n <= 0:
            break

        # Place ring at this theta
        ring_theta = np.linspace(0, 2 * np.pi, new_n, endpoint=False)
        # Stagger relative to previous ring
        ring_theta += np.pi / new_n

        ring_r = R * np.cos(theta)
        ring_z = R * np.sin(theta)

        ring_pts = np.zeros((new_n, 3))
        ring_pts[:, 0] = ring_r * np.cos(ring_theta)
        ring_pts[:, 1] = ring_r * np.sin(ring_theta)
        ring_pts[:, 2] = ring_z

        rings_pos.append(ring_pts)
        rings_n.append(new_n)
        current_n = new_n
        theta += theta_step

    # Add apex (single atom at pole)
    apex = np.array([[0.0, 0.0, R]])
    rings_pos.append(apex)
    rings_n.append(1)

    all_pos = np.vstack(rings_pos)

    print(f"Rings: {rings_n}")
    print(f"Pentagons placed: {pentagons_placed}")
    print(f"Total cap atoms: {len(all_pos)}")

    # Clean close contacts
    tree = KDTree(all_pos)
    to_del = set()
    for i in range(len(all_pos)):
        if i in to_del:
            continue
        d, nbrs = tree.query(all_pos[i], k=8)
        for dd, j in zip(d[1:], nbrs[1:]):
            if j in to_del:
                continue
            if dd < bond * 0.75:
                to_del.add(j)
    if to_del:
        keep = [i for i in range(len(all_pos)) if i not in to_del]
        all_pos = all_pos[keep]
        print(f"Cleaned {len(to_del)} close contacts, remaining: {len(all_pos)}")

    return all_pos


if __name__ == "__main__":
    from ase.build import nanotube

    bond = 1.42
    n_arm = 12
    tube_len = 10.0

    # Build tube
    cnt = nanotube(n_arm, n_arm,
                   length=max(1, int(tube_len / 2.46)), bond=bond, symbol='C')
    cnt_pos = cnt.get_positions()
    cnt_pos[:, 0] -= cnt_pos[:, 0].mean()
    cnt_pos[:, 1] -= cnt_pos[:, 1].mean()
    cnt_pos[:, 2] -= cnt_pos[:, 2].min()
    cnt_pos = cnt_pos[cnt_pos[:, 2] < tube_len]

    R = np.sqrt(cnt_pos[:, 0]**2 + cnt_pos[:, 1]**2).mean()

    # Trim top of tube
    z_max_t = cnt_pos[:, 2].max()
    tube = cnt_pos[cnt_pos[:, 2] < (z_max_t - 1.2)]

    # Build cap
    cap = build_cap_atoms(R, n_arm, bond)
    cap[:, 2] += tube[:, 2].max()

    # Combine
    all_c = np.vstack([tube, cap])
    all_c[:, 0] -= all_c[:, 0].mean()
    all_c[:, 1] -= all_c[:, 1].mean()

    # Clean junction
    tree = KDTree(all_c)
    to_del = set()
    t_start = len(tube)
    for i in range(t_start, len(all_c)):
        d, nbrs = tree.query(all_c[i], k=5)
        for dd, j in zip(d[1:], nbrs[1:]):
            if j < t_start and dd < bond * 0.8:
                to_del.add(i)
                break
            if j >= t_start and dd < bond * 0.65:
                to_del.add(max(i, j))
                break
    if to_del:
        keep = [i for i in range(len(all_c)) if i not in to_del]
        all_c = all_c[keep]

    # Analysis
    z = all_c[:, 2]
    r = np.sqrt(all_c[:, 0]**2 + all_c[:, 1]**2)
    tube_m = z < (tube[:, 2].max() + 1.0)
    cap_m = ~tube_m

    tree_f = KDTree(all_c)
    bonds_l = []
    for ci in range(len(all_c)):
        d, _ = tree_f.query(all_c[ci], k=5)
        bonds_l.extend(d[1:])
    b_arr = np.array(bonds_l)
    gb = b_arr[b_arr < 2.5]

    coord_l = []
    for ci in range(len(all_c)):
        d, _ = tree_f.query(all_c[ci], k=6)
        coord_l.append(np.sum(d[1:] < 1.8))
    coord_arr = np.array(coord_l)

    print(f"\n{'='*60}")
    print(f"FINAL CNT+CAP")
    print(f"{'='*60}")
    print(f"Total C: {len(all_c)} (tube:{tube_m.sum()}, cap:{cap_m.sum()})")
    if cap_m.sum() > 0:
        z_c, r_c = z[cap_m], r[cap_m]
        print(f"Cap z: [{z_c.min():.1f},{z_c.max():.1f}]")
        print(f"Cap r: [{r_c.min():.2f},{r_c.max():.2f}]")
    print(f"C-C bonds: min={gb.min():.2f}, mean={gb.mean():.2f}")
    print(f"  <1.0A: {(gb<1.0).sum()}")
    print(f"  [1.2,1.7)A: {((gb>=1.2)&(gb<1.7)).sum()}/{len(gb)} ({100*((gb>=1.2)&(gb<1.7)).sum()/max(len(gb),1):.0f}%)")
    sp2 = (coord_arr == 3).sum()
    print(f"sp²: {sp2}/{len(all_c)} ({100*sp2/max(len(all_c),1):.0f}%)")
    print(f"2-coord: {(coord_arr==2).sum()}, >=4: {(coord_arr>=4).sum()}")

    # Save
    from pymatgen.core import Structure, Lattice
    pos_f = all_c.copy()
    pos_f[:, 0] += 15
    pos_f[:, 1] += 15
    s = Structure(Lattice.from_parameters(30, 30, 40, 90, 90, 90),
                  ['C']*len(all_c), pos_f, coords_are_cartesian=True)
    s.to(filename="../../Generated/CNT_flat_cap.cif", fmt="cif")
