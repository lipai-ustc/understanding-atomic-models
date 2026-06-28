"""
build_seamless_cnt.py — Build seamless capped CNT using the flattening method.

Algorithm (from Reich, Li & Robertson 2005):
1. Build graphene lattice in 2D
2. Place 6 pentagons at positions for target (n,n) chirality
3. Each pentagon = cut 60° wedge from triangulation
4. The remaining lattice IS the cap+tube
5. Fold 2D graph to 3D with bond-length constraints
6. Result: one continuous sp² network, no seam
"""

import numpy as np
from scipy.spatial import KDTree
from pymatgen.core import Structure, Lattice


def build_graphene_graph(n_armchair, tube_length_A=10.0, bond=1.42):
    """
    Build the graph (adjacency list) for an (n,n) armchair capped CNT.

    The cap is defined by 6 pentagons placed on the graphene lattice.
    The pentagon positions are determined by the armchair chirality.
    The tube extends naturally from the cap boundary.

    Returns:
        positions_3d: (N, 3) array of atom positions
        bonds: list of (i, j) bond pairs
    """
    n = n_armchair

    # Graphene lattice vectors
    a = bond * np.sqrt(3)  # lattice constant
    a1 = np.array([a, 0.0])
    a2 = np.array([a / 2, a * np.sqrt(3) / 2])

    # Hexagon centers on the dual lattice
    # We'll work with the DUAL lattice (triangular)
    # Carbon atoms are the dual of the triangulation

    # For (n,n) armchair: the cap corresponds to a specific
    # triangular patch on the dual lattice.
    # 6 pentagons at the 6 vertices of the patch.

    # The dual lattice for (n,n) armchair:
    # - The cap region is a hexagon of side length n on the dual lattice
    # - 6 pentagons at the 6 corners of this hexagon
    # - The tube extends from the hexagon boundary

    # Build dual lattice points in a large triangular patch
    dual_pts = []
    dual_to_hex = {}  # maps dual index to hexagon center position

    max_range = 3 * n
    idx = 0
    for nx in range(-max_range, max_range + 1):
        for ny in range(-max_range, max_range + 1):
            pos = nx * a1 + ny * a2
            dual_pts.append(pos)
            dual_to_hex[idx] = pos
            idx += 1

    dual_pts = np.array(dual_pts)
    n_dual = len(dual_pts)

    # Identify the "cap hexagon": the 6 pentagon positions
    # For (n,n) armchair, the hexagon vertices on the dual lattice are:
    # (±n*a, 0), (±n/2*a, ±n*√3/2*a) in dual lattice coordinates
    cap_side = n  # hexagon side length in dual lattice units
    pentagon_dual = np.array([
        [cap_side * a, 0],
        [cap_side * a / 2, cap_side * a * np.sqrt(3) / 2],
        [-cap_side * a / 2, cap_side * a * np.sqrt(3) / 2],
        [-cap_side * a, 0],
        [-cap_side * a / 2, -cap_side * a * np.sqrt(3) / 2],
        [cap_side * a / 2, -cap_side * a * np.sqrt(3) / 2],
    ])

    # For each pentagon, we cut a 60° wedge in the triangulation
    # This means: in the dual lattice, these 6 vertices have degree 5 instead of 6

    # Build the triangulation of the dual lattice
    # We'll use a simplified approach: build carbon atoms directly
    # from the hexagonal lattice with pentagon modifications

    # Instead of complex graph operations, let's build the carbon
    # positions directly using the known structure:

    # The cap has specific ring counts that determine its shape
    # For (n,n) armchair: the cap closure follows a known pattern

    # Our earlier ring-construction with the correct topology:
    # 24 -> 22 -> 20 -> 18 -> 16 -> 14 -> 12 -> 10 -> 8 -> 6 -> 5 -> 1
    # Wait, that was for (12,12) with a specific cap.

    # Actually, let's use a more direct approach.
    # The graphene cap+tube as ONE graph, built layer by layer,
    # with pentagons placed at 60° intervals.

    # For (n,n) armchair:
    # Ring 0 (rim, connecting to tube): 2n atoms
    # The cap builds upward from rim with pentagon reductions
    # Each pentagon reduces the expected atom count by 1

    # Hmm, this is getting circular. Let me try a different strategy.

    return None  # placeholder


if __name__ == "__main__":
    print("This is a work in progress — implementing the flattening method")
