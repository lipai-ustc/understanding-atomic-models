"""
Pipeline: buckygen → planar graph → dual (carbon atoms) → sphere embedding → CIF.

buckygen generates triangulations of the sphere where all vertices have degree 5 or 6.
The DUAL of this triangulation is the fullerene carbon graph (all vertices degree 3).

Embedding strategy:
1. Triangulation: Tutte barycentric embedding with k fixed vertices on sphere
2. Force-directed refinement to equalize triangulation edges
3. Dual → carbon atom positions (face centroids, projected to sphere)
4. Carbon force-directed refinement to set C-C bonds to 1.42 Å
"""
import numpy as np
from scipy.spatial import KDTree, ConvexHull
from collections import defaultdict
import subprocess, sys, os

BUCKYGEN = "/tmp/buckygen-1.1/buckygen-1.1/buckygen"


# ============ 1. Graph generation (buckygen) ============

def run_buckygen(n_carbon):
    """Generate fullerene graph using buckygen. Returns (adj_tri, n_tri)."""
    n_tri = n_carbon // 2 + 2

    if n_tri <= 95:
        # Use ASCII output for small sizes
        proc = subprocess.run([BUCKYGEN, "-a", str(n_tri)],
                            capture_output=True)
        stdout = proc.stdout.decode('latin-1')
        for line in stdout.strip().split('\n'):
            line = line.strip()
            if line and not line.startswith('>'):
                return parse_ascii(line)
        raise RuntimeError(f"No ascii output from buckygen for n={n_tri}")
    else:
        # Binary planar_code for large sizes — read first graph only
        nbytes = 8 * n_tri + 50
        proc = subprocess.Popen([BUCKYGEN, str(n_tri)],
                               stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        try:
            data = proc.stdout.read(nbytes)
            if data[:15] == b'>>planar_code<<':
                data = data[15:]
            return parse_binary(data)
        finally:
            proc.kill()
            proc.wait()


def parse_ascii(line):
    """Parse ascii format: "N nbrs_0,nbrs_1,..." """
    parts = line.split(None, 1)
    n = int(parts[0])
    adj = [[] for _ in range(n)]
    for i, nbr_str in enumerate(parts[1].split(',')):
        for c in nbr_str:
            adj[i].append(ord(c) - 97)
    return adj, n


def parse_binary(data):
    """Parse binary planar_code: byte n, then n sections (indices + 0)"""
    n = data[0]
    adj = [[] for _ in range(n)]
    pos = 1
    for v in range(n):
        while data[pos] != 0:
            adj[v].append(data[pos] - 1)  # 1-based → 0-based
            pos += 1
        pos += 1  # skip zero
    return adj, n


def build_dual(adj_tri):
    """Convert triangulation adjacency to dual (carbon) graph."""
    n_tri = len(adj_tri)
    faces_set = set()
    for v in range(n_tri):
        nbrs = adj_tri[v]
        for i in range(len(nbrs)):
            f = tuple(sorted([v, nbrs[i], nbrs[(i + 1) % len(nbrs)]]))
            faces_set.add(f)

    faces = list(faces_set)
    n_carbon = len(faces)
    assert n_carbon == 2 * n_tri - 4, f"Euler: {n_carbon} != 2*{n_tri}-4"

    face_idx = {f: i for i, f in enumerate(faces)}

    edge_to_faces = defaultdict(list)
    for f in faces:
        a, b, c = f
        for e in [(a, b), (b, c), (c, a)]:
            edge_to_faces[tuple(sorted(e))].append(face_idx[f])

    adj_carbon = [[] for _ in range(n_carbon)]
    for fs in edge_to_faces.values():
        if len(fs) == 2:
            adj_carbon[fs[0]].append(fs[1])
            adj_carbon[fs[1]].append(fs[0])

    return adj_carbon, faces, face_idx, n_carbon


# ============ 2. Sphere embedding ============

def fibonacci_sphere(n, R):
    """Uniformly distributed n points on sphere of radius R."""
    pts = np.zeros((n, 3))
    phi = np.pi * (3.0 - np.sqrt(5.0))
    for i in range(n):
        y = 1.0 - (i / max(n - 1, 1)) * 2.0
        r = np.sqrt(1.0 - y * y)
        theta = phi * i
        pts[i] = [np.cos(theta) * r * R, y * R, np.sin(theta) * r * R]
    return pts


def spectral_embedding(adj, n, R, use_normalized=True):
    """Embed graph on sphere using Laplacian eigenvectors.

    The first 3 non-trivial eigenvectors of the graph Laplacian give (x,y,z)
    coordinates for a spherical embedding. Uses normalized Laplacian for better
    spectral properties on non-uniform triangulations.
    """
    from scipy.sparse import csr_matrix, diags
    from scipy.sparse.linalg import eigsh

    # Build sparse adjacency and degree matrices
    row, col = [], []
    deg = np.zeros(n, dtype=int)
    for u in range(n):
        deg[u] = len(adj[u])
        for v in adj[u]:
            row.append(u)
            col.append(v)

    A = csr_matrix((np.ones(len(row)), (row, col)), shape=(n, n))

    if use_normalized:
        # Normalized Laplacian: L_norm = I - D^{-1/2} A D^{-1/2}
        d_inv_sqrt = 1.0 / np.sqrt(deg)
        D_inv_sqrt = diags(d_inv_sqrt)
        L = csr_matrix(np.eye(n)) - D_inv_sqrt @ A @ D_inv_sqrt
    else:
        # Unnormalized Laplacian: L = D - A
        L = diags(deg.astype(float)) - A

    print(f"    Computing {'normalized ' if use_normalized else ''}Laplacian eigenvectors (n={n})...")
    eigvals, eigvecs = eigsh(L, k=8, which='SM')
    print(f"    Eigenvalues: {eigvals.round(6)}")

    # For normalized Laplacian, eigenvectors need to be transformed:
    # The "real" coordinates are D^{-1/2} * eigenvectors
    if use_normalized:
        eigvecs = d_inv_sqrt[:, None] * eigvecs

    # Skip λ=0 (index 0), take next 3 eigenvectors
    points = eigvecs[:, 1:4].copy()

    # Normalize to sphere
    norms = np.linalg.norm(points, axis=1)
    norms = np.maximum(norms, 1e-10)
    points = points / norms[:, None] * R

    ed = edge_stats(points, adj)
    print(f"    Spectral edges: {ed.mean():.3f}±{ed.std():.3f}")

    return points


def bfs_dist(adj, a, b):
    """BFS shortest path distance."""
    if a == b:
        return 0
    visited = {a}
    queue = [(a, 0)]
    for v, d in queue:
        for u in adj[v]:
            if u == b:
                return d + 1
            if u not in visited:
                visited.add(u)
                queue.append((u, d + 1))
    return 999


def edge_stats(points, adj):
    """Compute statistics of graph edge lengths."""
    dists = []
    for u in range(len(adj)):
        for v in adj[u]:
            if u < v:
                dists.append(np.linalg.norm(points[u] - points[v]))
    return np.array(dists)


def refine_triangulation(points, adj_tri, R, n_iter=5000):
    """Force-directed refinement of triangulation to equalize edge lengths."""
    n = len(adj_tri)
    edge_set = set()
    for u in range(n):
        for v in adj_tri[u]:
            if u < v:
                edge_set.add((u, v))

    n_faces = 2 * n - 4
    target = R * np.sqrt(16 * np.pi / (np.sqrt(3) * n_faces))
    repel_lo = target * 0.35
    repel_hi = target * 0.55
    print(f"    Tri refinement: target={target:.3f} Å (edges={len(edge_set)})")

    for it in range(n_iter):
        progress = it / max(n_iter - 1, 1)
        anneal = 1.0 - 0.9 * progress

        forces = np.zeros((n, 3))

        # Edge springs
        for u, v in edge_set:
            diff = points[v] - points[u]
            d = np.linalg.norm(diff)
            if d < 1e-10:
                continue
            f = (d - target) * diff / d
            forces[u] += f
            forces[v] -= f

        # Repulsion — stronger early, weaker late
        cutoff = repel_lo + (repel_hi - repel_lo) * (1 - anneal)
        tree = KDTree(points)
        for u, v in tree.query_pairs(cutoff, output_type='ndarray'):
            if (u, v) in edge_set or (v, u) in edge_set:
                continue
            diff = points[u] - points[v]
            d = np.linalg.norm(diff)
            if d < 1e-10:
                continue
            overlap = cutoff - d
            f = 10.0 * overlap * overlap / cutoff * diff / d
            forces[u] += f
            forces[v] -= f

        max_f = np.max(np.linalg.norm(forces, axis=1))
        dt = 0.005 * anneal
        alpha = min(dt, 0.2 / max_f) if max_f > 0.3 else dt
        points += alpha * forces
        points /= np.linalg.norm(points, axis=1)[:, None]
        points *= R

        if it % 1000 == 0:
            ed = edge_stats(points, adj_tri)
            print(f"    tri-refine {it}: edges={ed.mean():.3f}±{ed.std():.3f} target={target:.3f}")

    return points


def carbon_from_triangulation(points_tri, faces, face_idx, R):
    """Convert triangulation vertices → carbon positions (face centroids)."""
    n_carbon = len(faces)
    carbon = np.zeros((n_carbon, 3))
    for face, idx in face_idx.items():
        a, b, c = face
        ctr = (points_tri[a] + points_tri[b] + points_tri[c]) / 3.0
        carbon[idx] = ctr / np.linalg.norm(ctr) * R
    return carbon


def refine_carbon(points, adj_carbon, R, n_iter=5000):
    """Force-directed carbon refinement: bonds → 1.42 Å + dist-2 scaffolding."""
    n = len(adj_carbon)
    edge_set = set()
    for u in range(n):
        for v in adj_carbon[u]:
            if u < v:
                edge_set.add((u, v))

    # Distance-2 pairs
    dist2 = set()
    for u in range(n):
        for v in adj_carbon[u]:
            for w in adj_carbon[v]:
                if w != u and w not in adj_carbon[u] and u < w:
                    dist2.add((u, w))
    print(f"    Carbon refinement: {len(edge_set)} bonds, {len(dist2)} dist-2 pairs")

    target = 1.42
    target_d2 = 2.46
    repel_cutoff = 1.15

    for it in range(n_iter):
        progress = it / max(n_iter - 1, 1)
        anneal = 1.0 - 0.95 * progress
        dt = 0.008 * anneal + 0.0004

        forces = np.zeros((n, 3))

        # Bonds → 1.42 Å
        for u, v in edge_set:
            diff = points[v] - points[u]
            d = np.linalg.norm(diff)
            if d < 1e-10:
                continue
            f = (d - target) * diff / d
            forces[u] += f
            forces[v] -= f

        # Dist-2 scaffolding → ~2.46 Å
        for u, v in dist2:
            diff = points[v] - points[u]
            d = np.linalg.norm(diff)
            if d < 1e-10:
                continue
            f = 0.3 * (d - target_d2) * diff / d
            forces[u] += f
            forces[v] -= f

        # Repulsion
        tree = KDTree(points)
        for u, v in tree.query_pairs(repel_cutoff, output_type='ndarray'):
            if (u, v) in edge_set or (v, u) in edge_set:
                continue
            if (u, v) in dist2 or (v, u) in dist2:
                continue
            diff = points[u] - points[v]
            d = np.linalg.norm(diff)
            if d < 1e-10:
                continue
            overlap = repel_cutoff - d
            f = 12.0 * overlap * overlap / repel_cutoff * diff / d
            forces[u] += f
            forces[v] -= f

        max_f = np.max(np.linalg.norm(forces, axis=1))
        alpha = min(dt, 0.2 / max_f) if max_f > 0.4 else dt
        points += alpha * forces
        points /= np.linalg.norm(points, axis=1)[:, None]
        points *= R

        if it % 1000 == 0:
            be = np.array([np.linalg.norm(points[u] - points[v]) for u, v in edge_set])
            d2e = np.array([np.linalg.norm(points[u] - points[v]) for u, v in dist2])
            print(f"    carbon {it}: bonds={be.mean():.3f}±{be.std():.3f} "
                  f"d2={d2e.mean():.3f}±{d2e.std():.3f}")

    return points


# ============ 3. Coordination check ============

def check_coordination(points, adj, cutoff=1.8):
    """Geometric coordination check."""
    tree = KDTree(points)
    geo_deg = np.array([len(tree.query_ball_point(p, cutoff)) - 1 for p in points])
    sp2 = np.sum(geo_deg == 3)
    over = np.sum(geo_deg > 3)
    under = np.sum(geo_deg < 3)
    return sp2, over, under


# ============ 4. Main ============

def build_fullerene(n_carbon, R=None):
    """Build a fullerene with n_carbon atoms using buckygen + sphere embedding."""
    if R is None:
        R = np.sqrt(n_carbon * 2.62 / (4 * np.pi))

    print(f"\n{'='*60}")
    print(f"Building C{n_carbon}, R={R:.2f} Å")
    print(f"{'='*60}")

    # 1. Graph topology
    print("1. buckygen → triangulation graph...")
    adj_tri, n_tri = run_buckygen(n_carbon)
    deg5 = sum(1 for a in adj_tri if len(a) == 5)
    deg6 = sum(1 for a in adj_tri if len(a) == 6)
    print(f"   {n_tri} vertices (deg-5: {deg5}, deg-6: {deg6})")

    # 2. Dual → carbon graph
    print("2. Dual → carbon graph...")
    adj_carbon, faces, face_idx, n_c = build_dual(adj_tri)
    print(f"   {n_c} carbon atoms (all deg-3: {sum(1 for a in adj_carbon if len(a)==3)})")

    # 3. Spectral embedding of CARBON graph directly (degree-3 cubic graph)
    print("3. Spectral embedding of carbon graph...")
    points = spectral_embedding(adj_carbon, n_c, R)

    # 4. Carbon refinement
    print("4. Carbon force-directed refinement...")
    points = refine_carbon(points, adj_carbon, R, n_iter=3000)

    # Final check
    sp2, over, under = check_coordination(points, adj_carbon)
    be = edge_stats(points, adj_carbon)
    print(f"\n{'='*60}")
    print(f"RESULTS: C{n_c}")
    print(f"  Bond lengths: {be.mean():.4f} ± {be.std():.4f} Å (target 1.42)")
    print(f"  sp² (geo deg=3): {sp2}/{n_c} ({100*sp2/n_c:.1f}%)")
    print(f"  Over-coordinated: {over}, Under-coordinated: {under}")
    print(f"{'='*60}\n")

    return points, adj_carbon


if __name__ == "__main__":
    n_atoms = int(sys.argv[1]) if len(sys.argv) > 1 else 60

    points, adj = build_fullerene(n_atoms)
    n_c = len(points)

    # Write CIF
    from pymatgen.core import Structure, Lattice
    lattice = Lattice(np.eye(3) * 100)
    species = ["C"] * n_c
    struct = Structure(lattice, species, points / 100.0, coords_are_cartesian=False)
    fname = f"Generated/C{n_atoms}_buckygen.cif"
    struct.to(filename=fname)
    print(f"Written to {fname}")

    # Write XYZ
    with open(f"Generated/C{n_atoms}_buckygen.xyz", "w") as f:
        f.write(f"{n_c}\nC{n_atoms} from buckygen + sphere embedding\n")
        for p in points:
            f.write(f"C {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}\n")
    print(f"Written to Generated/C{n_atoms}_buckygen.xyz")
