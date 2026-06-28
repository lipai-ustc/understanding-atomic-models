"""
fullerene_builder.py — Build fullerenes and hemisphere caps via buckygen + spectral embedding.

Pipeline: buckygen → graph topology → spectral embedding → force-directed refinement.

Requires buckygen compiled at BUCKYGEN_PATH. Falls back to simple geometric caps if unavailable.
"""

import numpy as np
from scipy.spatial import KDTree
from collections import defaultdict
import subprocess, sys, os, math

BUCKYGEN_PATH = "/tmp/buckygen-1.1/buckygen-1.1/buckygen"


# ===== Buckygen interface =====

def _check_buckygen():
    """Return True if buckygen binary exists and is executable."""
    return os.path.isfile(BUCKYGEN_PATH) and os.access(BUCKYGEN_PATH, os.X_OK)


def run_buckygen(n_carbon):
    """Generate fullerene graph using buckygen. Returns (adj_tri, n_tri)."""
    n_tri = n_carbon // 2 + 2
    if n_tri <= 95:
        proc = subprocess.run([BUCKYGEN_PATH, "-a", str(n_tri)],
                            capture_output=True)
        stdout = proc.stdout.decode('latin-1')
        for line in stdout.strip().split('\n'):
            line = line.strip()
            if line and not line.startswith('>'):
                return _parse_ascii(line)
        raise RuntimeError(f"No ascii output from buckygen for n={n_tri}")
    else:
        nbytes = 8 * n_tri + 50
        proc = subprocess.Popen([BUCKYGEN_PATH, str(n_tri)],
                               stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        try:
            data = proc.stdout.read(nbytes)
            if data[:15] == b'>>planar_code<<':
                data = data[15:]
            return _parse_binary(data)
        finally:
            proc.kill()
            proc.wait()


def _parse_ascii(line):
    parts = line.split(None, 1)
    n = int(parts[0])
    adj = [[] for _ in range(n)]
    for i, nbr_str in enumerate(parts[1].split(',')):
        for c in nbr_str:
            adj[i].append(ord(c) - 97)
    return adj, n


def _parse_binary(data):
    n = data[0]
    adj = [[] for _ in range(n)]
    pos = 1
    for v in range(n):
        while data[pos] != 0:
            adj[v].append(data[pos] - 1)
            pos += 1
        pos += 1
    return adj, n


# ===== Dual graph =====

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


# ===== Sphere embedding =====

def spectral_embedding(adj, n, R, use_normalized=True):
    """Embed graph on sphere using normalized Laplacian eigenvectors."""
    from scipy.sparse import csr_matrix, diags
    from scipy.sparse.linalg import eigsh

    row, col = [], []
    deg = np.zeros(n, dtype=int)
    for u in range(n):
        deg[u] = len(adj[u])
        for v in adj[u]:
            row.append(u); col.append(v)

    A = csr_matrix((np.ones(len(row)), (row, col)), shape=(n, n))
    if use_normalized:
        d_inv_sqrt = 1.0 / np.sqrt(deg)
        D_inv_sqrt = diags(d_inv_sqrt)
        L = csr_matrix(np.eye(n)) - D_inv_sqrt @ A @ D_inv_sqrt
    else:
        L = diags(deg.astype(float)) - A

    eigvals, eigvecs = eigsh(L, k=8, which='SM')
    if use_normalized:
        eigvecs = d_inv_sqrt[:, None] * eigvecs

    points = eigvecs[:, 1:4].copy()
    norms = np.linalg.norm(points, axis=1)
    norms = np.maximum(norms, 1e-10)
    points = points / norms[:, None] * R
    return points


def edge_stats(points, adj):
    dists = []
    for u in range(len(adj)):
        for v in adj[u]:
            if u < v:
                dists.append(np.linalg.norm(points[u] - points[v]))
    return np.array(dists)


def refine_carbon(points, adj_carbon, R, n_iter=3000):
    """Force-directed refinement: bonds -> 1.42 Å + dist-2 scaffolding."""
    n = len(adj_carbon)
    edge_set = set()
    for u in range(n):
        for v in adj_carbon[u]:
            if u < v:
                edge_set.add((u, v))

    dist2 = set()
    for u in range(n):
        for v in adj_carbon[u]:
            for w in adj_carbon[v]:
                if w != u and w not in adj_carbon[u] and u < w:
                    dist2.add((u, w))

    target, target_d2, repel_cutoff = 1.42, 2.46, 1.15

    for it in range(n_iter):
        progress = it / max(n_iter - 1, 1)
        anneal = 1.0 - 0.95 * progress
        dt = 0.008 * anneal + 0.0004
        forces = np.zeros((n, 3))

        for u, v in edge_set:
            diff = points[v] - points[u]
            d = np.linalg.norm(diff)
            if d < 1e-10: continue
            f = (d - target) * diff / d
            forces[u] += f; forces[v] -= f

        for u, v in dist2:
            diff = points[v] - points[u]
            d = np.linalg.norm(diff)
            if d < 1e-10: continue
            f = 0.3 * (d - target_d2) * diff / d
            forces[u] += f; forces[v] -= f

        tree = KDTree(points)
        for u, v in tree.query_pairs(repel_cutoff, output_type='ndarray'):
            if (u, v) in edge_set or (v, u) in edge_set: continue
            if (u, v) in dist2 or (v, u) in dist2: continue
            diff = points[u] - points[v]
            d = np.linalg.norm(diff)
            if d < 1e-10: continue
            overlap = repel_cutoff - d
            f = 12.0 * overlap * overlap / repel_cutoff * diff / d
            forces[u] += f; forces[v] -= f

        max_f = np.max(np.linalg.norm(forces, axis=1))
        alpha = min(dt, 0.2 / max_f) if max_f > 0.4 else dt
        points += alpha * forces
        points /= np.linalg.norm(points, axis=1)[:, None]
        points *= R

    return points


# ===== Main API =====

def build_fullerene(n_carbon, R=None):
    """Build a full fullerene of n_carbon atoms. Returns (points, adj_carbon)."""
    if not _check_buckygen():
        raise RuntimeError(f"buckygen not found at {BUCKYGEN_PATH}")

    if R is None:
        R = np.sqrt(n_carbon * 2.62 / (4 * np.pi))

    adj_tri, n_tri = run_buckygen(n_carbon)
    adj_carbon, faces, face_idx, n_c = build_dual(adj_tri)
    points = spectral_embedding(adj_carbon, n_c, R)
    points = refine_carbon(points, adj_carbon, R)
    return points, adj_carbon


def nearest_icosahedral_size(target_N):
    """Find nearest icosahedral fullerene size N = 20*(h²+hk+k²)."""
    best_N, best_diff = 60, abs(target_N - 60)
    for h in range(1, 10):
        for k in range(0, h + 1):
            N = 20 * (h * h + h * k + k * k)
            diff = abs(N - target_N)
            if diff < best_diff:
                best_N, best_diff = N, diff
    return best_N


def build_hemisphere_cap(radius, direction='+z'):
    """Build a fullerene hemisphere cap with given radius.

    Uses buckygen pipeline for the nearest icosahedral fullerene,
    then cuts a hemisphere. Falls back to simple geometric cap if buckygen unavailable.
    """
    target_N = int(4 * np.pi * radius * radius / 2.62)
    best_N = nearest_icosahedral_size(target_N)

    if _check_buckygen():
        try:
            R = radius  # approximate
            points, adj = build_fullerene(best_N, R=R)
            # Cut hemisphere
            z_mean = points[:, 2].mean()
            keep = set()
            for i in range(len(points)):
                if direction == '+z' and points[i, 2] >= z_mean:
                    keep.add(i)
                elif direction == '-z' and points[i, 2] <= z_mean:
                    keep.add(i)
            # Include rim atoms bonded to the cut half
            for i in list(keep):
                for j in adj[i]:
                    dz = points[j, 2] - z_mean
                    if direction == '+z':
                        if dz >= -0.2 * radius and j not in keep:
                            keep.add(j)
                    else:
                        if dz <= 0.2 * radius and j not in keep:
                            keep.add(j)
            pts = points[list(keep)]
            return np.array(pts), ['C'] * len(pts)
        except Exception as e:
            print(f"  Fullerene builder failed ({e}), falling back to simple cap")

    return _simple_hemisphere(radius, direction)


def _simple_hemisphere(radius, direction='+z'):
    """Simple hemispherical carbon shell (fallback without buckygen)."""
    area = 2 * np.pi * radius * radius
    n_atoms = int(area / 2.62)
    n_rings = max(3, int(math.sqrt(n_atoms / np.pi)))
    coords = []
    for i in range(n_rings):
        theta = (i + 0.5) / n_rings * np.pi / 2
        z = radius * np.cos(theta)
        r_ring = radius * np.sin(theta)
        n_circ = max(3, int(2 * np.pi * r_ring / 1.42))
        for j in range(n_circ):
            phi = 2 * np.pi * j / n_circ + (i % 2) * np.pi / n_circ
            coords.append([r_ring * np.cos(phi), r_ring * np.sin(phi), z])
    pts = np.array(coords)
    # Center base at z=0
    if direction == '+z':
        pts[:, 2] -= radius
    else:
        pts[:, 2] += radius
        pts[:, 2] *= -1
    return pts, ['C'] * len(pts)


def build_cnt(n, m, length, bond=1.42):
    """Build a carbon nanotube using ASE or fallback manual construction.

    `length` is in Angstroms. Converted to ASE cell repeats internally.
    """
    # Compute unit cell length along tube axis
    dR = math.gcd(2 * n + m, 2 * m + n)
    a_cc = 2.46  # graphene lattice constant
    cell_len = a_cc * math.sqrt(3 * (n * n + m * m + n * m)) / dR
    n_cells = max(1, int(length / cell_len) + 1)

    try:
        from ase.build import nanotube
        atoms = nanotube(n, m, length=n_cells, bond=bond, symbol='C')
        coords = atoms.get_positions()
        species = ['C'] * len(atoms)
        return np.array(coords), species
    except ImportError:
        pass

    # Manual fallback: place atoms on cylindrical surface
    cc = bond
    n_sq, m_sq, nm = n * n, m * m, n * m
    diameter = a_cc * math.sqrt(n_sq + m_sq + nm) / math.pi
    radius = diameter / 2.0

    n_rings = max(2, int(length / (cc * math.sqrt(3) / 2)) + 2)
    atoms_per_ring = 2 * (n + m)
    n_total = n_rings * atoms_per_ring

    coords = np.zeros((n_total, 3))
    ring_height = cc * math.sqrt(3) / 2.0
    for i in range(n_rings):
        z = i * ring_height
        for j in range(atoms_per_ring):
            angle = 2 * math.pi * j / atoms_per_ring + (i % 2) * math.pi / atoms_per_ring
            coords[i * atoms_per_ring + j] = [radius * math.cos(angle), radius * math.sin(angle), z]

    return coords, ['C'] * n_total
