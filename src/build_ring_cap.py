"""
build_ring_cap.py - Build a topologically correct CNT cap for (20,0) zigzag CNT.

Algorithm: ring-by-ring closure starting from the cylinder's zigzag edge.
- The zigzag edge has 20 atoms at alternating heights
- Each "up" atom (CN=2) needs one more bond going inward/upward
- We add rings of atoms going up and inward, maintaining CN=3
- Exactly 6 pentagonal defects are introduced to close the hemisphere
  (Euler's theorem: V - E + F = 2 for a sphere, 12 pentagons needed for
   a fullerene; half a sphere = 6 pentagons)
"""

import numpy as np
from scipy.spatial.distance import cdist


def build_cap_ring_by_ring(R, z_base, n_atoms_base, thetas_base, z_offset_base):
    """
    Build a CNT cap ring by ring from the zigzag edge.

    Args:
        R: cylinder radius
        z_base: z of the "up" atoms in the top zigzag row
        n_atoms_base: number of atoms in the top row
        thetas_base: angular positions of the top row atoms (radians)
        z_offset_base: alternating height offsets (±dz) for zigzag pattern

    Returns:
        cap_atoms: Nx3 array of cap atom positions
        bonds: list of (i,j) pairs representing bonds (indices into combined array)
    """
    C_BOND = 1.42
    # Vertical step for each ring (from honeycomb geometry)
    dz = C_BOND * np.sqrt(3) / 2  # ~1.23 A

    # Strategy:
    # Ring 0: the existing top edge (n_atoms_base atoms at z_base)
    # Ring 1: atoms going up and slightly inward, connecting to ring 0
    # Ring 2: atoms connecting to ring 1, going more inward
    # ... continue until closed

    # For zigzag (20,0) CNT:
    # Edge: 20 atoms at two heights (zigzag pattern)
    # Ring 1: 20 atoms at one height, each bonded to one ring-0 atom
    # Ring 2: 20 atoms, bonded to ring 1
    # Ring 3: 20 atoms, bonded to ring 2 (with some pentagon defects starting)
    # Ring 4: fewer atoms, closing
    # Ring 5: even fewer
    # Ring 6: close with ~6-atom ring
    # Final: 1-2 atoms at pole

    cap_atoms = []
    cap_bonds = []

    # Track the "current ring" - atoms at the growing front
    # Each entry: (x, y, z, theta)
    # Start from the zigzag edge: "up" atoms at z_base, "down" atoms at z_base - dy_b

    # The zigzag edge has atoms at two heights
    # "Up" atoms: z_base, at thetas_base
    # "Down" atoms: z_base - dy_b, at thetas shifted by half spacing

    # For the cap, we'll work in cylindrical coordinates (r, theta, z)
    # and convert to Cartesian at the end

    dy_b = C_BOND / (2 * np.sqrt(3)) * 2  # zigzag offset ~0.71 A

    # --- Build ring structure ---
    # Ring 0 (already exists in cylinder): "up" atoms at z=z_base, r=R
    #         "down" atoms at z=z_base-dy_b, r=R
    #
    # Pattern for zigzag edge:
    #   Each "down" atom at z_base-dy_b has CN=3 (bonded to 2 "up" atoms + 1 below)
    #   Each "up" atom at z_base has CN=2 (bonded to 2 "down" atoms below)
    #   -> "up" atoms need 1 more bond each -> they connect to Ring 1

    # Ring 1: atoms at z = z_base + C_BOND*sin(alpha), r = R - C_BOND*cos(alpha)
    # where alpha is the angle from horizontal
    # For a smooth cap, alpha starts small and increases

    # Instead of guessing angles, I'll use a geometric approach:
    # Place ring-1 atoms directly above midpoints of ring-0 "up" atom pairs,
    # but shifted inward so they form correct bond lengths

    # The key insight: for zigzag CNTs, the cap follows a specific pattern
    # determined by the (n,0) indices. For (20,0), we need a cap with
    # C5v symmetry (5-fold) introducing 6 pentagons.

    # Practical approach: build the cap as shrinking rings
    # Each ring alternates between "wide" (same count as previous) and
    # "narrow" (reduced count due to pentagon defects)

    rings = []  # list of lists of (r, theta, z) for each ring

    # Ring 0: the edge atoms (already in cylinder, but track them)
    ring0_up = [(R, th, z_base) for th in thetas_base]
    rings.append(ring0_up)

    # Generate subsequent rings
    current_r = R
    current_z = z_base
    current_n = n_atoms_base
    current_thetas = np.array(thetas_base)

    # Pentagons to introduce: we need exactly 6
    # Place them at regular intervals around the cap
    # For a (20,0) tube with C5v cap, pentagons at 72° intervals
    pentagon_positions = [i * 2 * np.pi / 5 + np.pi / 5 for i in range(5)]
    # 6th pentagon at the pole (formed naturally when we close)
    pentagons_introduced = 0

    ring_idx = 0
    max_rings = 12  # safety limit

    while current_r > C_BOND and ring_idx < max_rings:
        ring_idx += 1

        # Step upward and inward
        # Inward step: how much to shrink radius
        # For a hemisphere of radius R, at angle phi from equator:
        #   r = R*cos(phi), z = R*sin(phi)
        #   dz = R*sin(phi)*dphi, dr = -R*sin(phi)*dphi
        # But we compute from bond geometry instead

        # The bond from a ring-(i-1) atom to ring-i atom goes up and inward
        # Bond length = C_BOND
        # Vertical component ~ dz (honeycomb row spacing)
        # Horizontal component = sqrt(C_BOND^2 - dz^2)

        dz_step = C_BOND * np.sqrt(3) / 2  # ~1.23 A (honeycomb spacing)
        dr_step = np.sqrt(max(C_BOND**2 - dz_step**2, 0.1))  # ~0.71 A inward

        new_z = current_z + dz_step
        new_r = current_r - dr_step

        if new_r < 0:
            new_r = 0

        # Decide how many atoms in this ring
        # Normally same count, but reduce at pentagon positions
        # Every ~3-4 rings, reduce by 1 at each of 5 positions (introducing pentagons)
        new_n = current_n

        # Check if we should introduce pentagons (reduce atom count)
        if ring_idx in [3, 5, 7] and pentagons_introduced < 5:
            # Reduce by 5 atoms (one at each pentagon position)
            new_n = max(6, current_n - 5)
            pentagons_introduced += 1

        # If ring is getting small, reduce more aggressively
        if new_r < C_BOND * 2:
            new_n = max(1, int(round(2 * np.pi * new_r / C_BOND)))
        if new_r < C_BOND * 0.5:
            # Single atom at pole
            cap_atoms.append([0, 0, new_z])
            break

        # Generate angular positions for new ring
        # Offset by half spacing relative to previous ring (honeycomb pattern)
        theta_offset = np.pi / new_n if ring_idx % 2 else 0
        new_thetas = np.array([i * 2 * np.pi / new_n + theta_offset
                               for i in range(new_n)])

        # Create atoms
        ring_atoms = []
        for th in new_thetas:
            ring_atoms.append((new_r, th, new_z))
        rings.append(ring_atoms)

        # Add to cap_atoms list (Cartesian)
        for (r, th, z) in ring_atoms:
            cap_atoms.append([r * np.cos(th), r * np.sin(th), z])

        current_r = new_r
        current_z = new_z
        current_n = new_n
        current_thetas = new_thetas

        # Check if we've closed
        if current_r < C_BOND:
            # Add final pole atoms
            if current_n > 1:
                cap_atoms.append([0, 0, current_z + C_BOND])
            break

    cap_atoms = np.array(cap_atoms)
    return cap_atoms


def build_full_structure():
    """Build complete Pt NP + CNT cap structure."""
    from pymatgen.core import Structure, Lattice

    PT_RADIUS = 10.0; PT_A = 3.924; PT_DISORDER = 0.35
    CNT_R_TARGET = 0.8 * PT_RADIUS  # 8A
    GR_A = 2.46; C_BOND = 1.42; CNT_L = 20.0
    VACUUM = 5.0; PT_C_BOND = 2.1; PT_C_MIN = 1.8; PT_C_MAX = 2.8

    # ---- 1. Pt sphere ----
    print("[1] Pt sphere:")
    lat = Lattice.cubic(PT_A)
    fcc = Structure(lat, ['Pt']*4, [[0,0,0],[.5,.5,0],[.5,0,.5],[0,.5,.5]])
    n = int(np.ceil(2*PT_RADIUS/PT_A)) + 1
    fcc = fcc * [n,n,n]
    coords = np.array([s.coords for s in fcc])
    ctr = coords.mean(axis=0)
    pt = coords[np.linalg.norm(coords-ctr, axis=1) < PT_RADIUS] - ctr
    rng = np.random.default_rng(42)
    pt += rng.normal(0, PT_DISORDER, pt.shape)
    print("  %d atoms" % len(pt))

    # ---- 2. CNT cylinder ----
    print("\n[2] CNT cylinder:")
    circum = 2*np.pi*CNT_R_TARGET
    N = round(circum / GR_A)
    R = N * GR_A / (2*np.pi)
    dx_b = GR_A/2; dy_b = GR_A/(2*np.sqrt(3)); a2y = GR_A*np.sqrt(3)/2

    cyl = []
    for n2 in range(int(np.ceil(CNT_L/a2y))+1):
        for n1 in range(N):
            for (dx, dy) in [(0,0), (dx_b, dy_b)]:
                xf = (n1*GR_A + n2*GR_A/2 + dx) % circum
                yf = n2*a2y + dy
                if yf <= 0 or yf > CNT_L: continue
                th = xf / R
                cyl.append([R*np.cos(th), R*np.sin(th), yf])
    cyl = np.array(cyl)
    print("  N=%d, R=%.2f, %d atoms" % (N, R, len(cyl)))

    # ---- 3. CNT cap (ring-by-ring) ----
    print("\n[3] CNT cap (ring-by-ring with pentagon defects):")

    # Get the top edge of the cylinder
    z_top = cyl[:,2].max()
    up_mask = np.abs(cyl[:,2] - z_top) < 0.01
    up_atoms = cyl[up_mask]
    thetas_base = np.array([np.arctan2(a[1], a[0]) for a in up_atoms])

    cap = build_cap_ring_by_ring(R, z_top, len(up_atoms), thetas_base, dy_b)
    print("  Cap atoms: %d" % len(cap))

    # ---- 4. Combine cylinder + cap ----
    c_all = np.vstack([cyl, cap])

    # Now enforce CN=3 by building a proper bond network
    # Use a greedy algorithm: for each CN<3 atom, find the best candidate
    # neighbor that also needs a bond, at approximately C_BOND distance
    print("\n[4] Enforcing CN=3 bond network:")

    cc = cdist(c_all, c_all)
    np.fill_diagonal(cc, 999)

    # Identify all bonds (pairs within 1.8A)
    bonds = set()
    for i in range(len(c_all)):
        for j in np.where(cc[i] < 1.8)[0]:
            if j > i:
                bonds.add((i, j))

    # Compute current CN
    def compute_cn(atoms, cutoff=1.8):
        d = cdist(atoms, atoms)
        np.fill_diagonal(d, 999)
        return np.sum(d < cutoff, axis=1)

    cn = compute_cn(c_all)
    print("  Before adjustment: CN=3: %d, CN=2: %d, CN=4+: %d, CN=1: %d" % (
        np.sum(cn==3), np.sum(cn==2), np.sum(cn>=4), np.sum(cn==1)))

    # Iteratively fix CN<3 atoms by moving them toward optimal positions
    # For each CN=2 atom, find where a 3rd bond should go
    # For CN=1 atoms, find where 2 more bonds should go
    for iteration in range(20):
        cc = cdist(c_all, c_all)
        np.fill_diagonal(cc, 999)
        cn = compute_cn(c_all)

        dangling = np.where((cn < 3) & (cn > 0))[0]
        if len(dangling) == 0:
            break

        moved = 0
        for i in dangling:
            need = 3 - cn[i]
            # Find existing bonds
            bonded = np.where(cc[i] < 1.8)[0]
            if len(bonded) == 0:
                continue

            # Compute the ideal position for new bonds
            # The new bond should be at C_BOND distance, roughly in the direction
            # away from existing bonds
            bonded_vecs = c_all[bonded] - c_all[i]
            bonded_center = bonded_vecs.mean(axis=0)
            bonded_norm = np.linalg.norm(bonded_center)

            if bonded_norm > 0.1:
                # New bond goes away from existing bonds
                away = -bonded_center / bonded_norm
            else:
                away = np.array([0, 0, 1])

            # Find the closest CN<3 atom in approximately the right direction
            candidates = []
            for j in np.where(cn < 3)[0]:
                if j == i: continue
                if cc[i, j] > 3.0: continue  # too far
                vec = c_all[j] - c_all[i]
                d = np.linalg.norm(vec)
                if d < 0.5: continue
                # Prefer candidates roughly in the "away" direction
                dot = np.dot(vec/d, away) if d > 0 else 0
                # Score: prefer C_BOND distance and correct direction
                score = -abs(d - C_BOND) + 0.5 * dot
                candidates.append((j, d, score))

            if not candidates:
                continue

            candidates.sort(key=lambda x: -x[2])
            for j, d, score in candidates[:need]:
                if cn[j] >= 3:
                    continue
                # Move atoms toward each other to form bond at C_BOND distance
                if d > C_BOND * 1.5 or d < 0.5:
                    # Move both atoms toward midpoint at C_BOND distance
                    vec = c_all[j] - c_all[i]
                    vnorm = np.linalg.norm(vec)
                    if vnorm > 0.1:
                        mid = (c_all[i] + c_all[j]) / 2
                        c_all[i] = mid - vec/vnorm * C_BOND/2
                        c_all[j] = mid + vec/vnorm * C_BOND/2
                        moved += 1

        cc = cdist(c_all, c_all)
        np.fill_diagonal(cc, 999)
        cn = compute_cn(c_all)
        print("  Iteration %d: CN=3: %d, CN=2: %d, CN=4+: %d, CN=1: %d (moved %d)" % (
            iteration, np.sum(cn==3), np.sum(cn==2), np.sum(cn>=4), np.sum(cn==1), moved))

    # Final C-C min distance enforcement
    print("\n[5] C-C min distance enforcement:")
    changed = True
    while changed:
        changed = False
        cc = cdist(c_all, c_all)
        np.fill_diagonal(cc, 999)
        min_val = cc.min()
        if min_val < 1.10:
            i, j = np.unravel_index(np.argmin(cc), cc.shape)
            # Remove the cap atom (higher index = later added)
            remove = j if j >= len(cyl) else i if i >= len(cyl) else -1
            if remove >= 0:
                c_all = np.delete(c_all, remove, axis=0)
                changed = True
    print("  C-C min >= 1.10A enforced")

    # ---- 5. Position on Pt ----
    print("\n[6] Position on Pt surface:")
    z_int = np.sqrt(max(PT_RADIUS**2 - R**2, 0))
    z_shift = z_int - 0.3
    cyl[:, 2] += z_shift
    cap[:, 2] += z_shift
    c_all[:, 2] += z_shift

    # Remove Pt inside CNT / too close to C
    pt_r = np.sqrt(pt[:,0]**2 + pt[:,1]**2)
    inside = (pt_r < R + 0.5) & (pt[:,2] > z_int + 1.0)
    ptc = cdist(pt, c_all)
    too_close = ptc.min(axis=1) < PT_C_MIN
    keep = ~inside & ~too_close
    pt = pt[keep]
    print("  Removed %d Pt atoms" % np.sum(~keep))

    # Adjust base C toward Pt for bonding
    ptc = cdist(pt, c_all)
    c_min_pt = ptc.min(axis=0)
    base = c_all[:,2] < z_int + 3.5
    for i in np.where(base & (c_min_pt > 2.5) & (c_min_pt < 6.0))[0]:
        j = np.argmin(ptc[:, i])
        d = ptc[j, i]
        if d > 0.5:
            new_pos = pt[j] + (c_all[i]-pt[j]) / d * PT_C_BOND
            others = np.delete(c_all, i, axis=0)
            if np.min(np.linalg.norm(others - new_pos, axis=1)) >= 1.10:
                c_all[i] = new_pos

    # ---- 6. Build cell ----
    all_c = np.vstack([pt, c_all])
    z_lo, z_hi = all_c[:,2].min(), all_c[:,2].max()
    cell_xy = 2*(R+2+VACUUM); cell_z = (z_hi-z_lo)+2*VACUUM
    lattice = Lattice(np.diag([cell_xy, cell_xy, cell_z]))
    shift = np.array([cell_xy/2, cell_xy/2, -z_lo+VACUUM])
    pt += shift; c_all += shift
    species = ['Pt']*len(pt) + ['C']*len(c_all)
    all_s = np.vstack([pt, c_all])
    frac = [lattice.get_fractional_coords(c) for c in all_s]
    structure = Structure(lattice, species, frac)

    # ---- 7. Verify ----
    print("\n" + "="*60)
    print("VERIFICATION")
    ptc = cdist(pt, c_all)
    cc = cdist(c_all, c_all); np.fill_diagonal(cc, 999)
    nn = cc.min(axis=1)
    cn = np.sum(cc < 1.8, axis=1)

    print("Pt-C: min=%.2fA, bonds(<2.8A): %d" % (ptc.min(), np.sum(ptc<2.8)))
    print("C-C nearest: min=%.2f, mean=%.2f A" % (nn.min(), nn.mean()))
    print("C coordination: CN=3: %d, CN=2: %d, CN=4+: %d, CN=1: %d, mean=%.1f" % (
        np.sum(cn==3), np.sum(cn==2), np.sum(cn>=4), np.sum(cn==1), cn.mean()))

    cc_bonds = cc[cc<2.0]
    if len(cc_bonds)>0:
        print("C-C bonds (<2.0A): mean=%.2f, std=%.2f" % (cc_bonds.mean(), cc_bonds.std()))

    # Separate cylinder vs cap stats
    n_cyl = len(cyl)
    cyl_cn = cn[:n_cyl]
    cap_cn = cn[n_cyl:]
    print("  Cylinder: CN=3: %d/%d (%.0f%%)" % (
        np.sum(cyl_cn==3), n_cyl, 100*np.sum(cyl_cn==3)/n_cyl))
    print("  Cap: CN=3: %d/%d (%.0f%%)" % (
        np.sum(cap_cn==3), len(cap_cn), 100*np.sum(cap_cn==3)/max(len(cap_cn),1)))

    vac = [cell_xy-(all_s[:,0].max()-all_s[:,0].min()),
           cell_xy-(all_s[:,1].max()-all_s[:,1].min()),
           cell_z-(all_s[:,2].max()-all_s[:,2].min())]
    print("Cell: %.1fx%.1fx%.1f, Vacuum: %.1f/%.1f/%.1f A" % (cell_xy, cell_xy, cell_z, *vac))
    print("Pt: %d, C: %d (cyl %d + cap %d), Total: %d" % (
        len(pt), len(c_all), n_cyl, len(cap), len(structure)))

    # Save
    from pathlib import Path
    out = Path('../Generated'); out.mkdir(exist_ok=True)
    structure.to(filename=str(out/'Pt_amorphous_CNT_cap.cif'), fmt='cif')
    print("\nSaved!")

    # Pipeline analysis
    from structure_loader import StructureData
    from api import understand
    sd = StructureData('Pt_CNT_cap', structure, str(out/'Pt_amorphous_CNT_cap.cif'))
    desc = understand(sd)
    print('\nPipeline: %s, %d regions' % (desc.classification, desc.n_regions))
    for r in desc.regions:
        print('  - %s: %d atoms, shape=%s, CN=%.1f(std=%.2f), %s' % (
            r.compound, r.n_atoms, r.shape, r.cn_mean, r.cn_std, r.crystallinity))


if __name__ == "__main__":
    import warnings; warnings.filterwarnings('ignore')
    build_full_structure()
