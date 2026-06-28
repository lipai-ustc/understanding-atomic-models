"""
generate_initial_structures.py

Generate initial crystal supercells for ALL target compositions,
organized by tier for melt-quench amorphous generation via Allegro.

Usage:  python generate_initial_structures.py
Output: structures/<Tier>/<Composition>/POSCAR

Total: ~30 compositions across 4 tiers.
"""

import numpy as np
from pathlib import Path
from pymatgen.core import Structure, Lattice

OUT_DIR = Path(__file__).resolve().parent / "structures"

# ===== Crystal structure database =====
# Each entry: (spacegroup, lattice_params, species, wyckoff_positions, description)
# lattice_params: (a, b, c, alpha, beta, gamma) or just a for cubic

CRYSTAL_DB = {
    # ===== Tier 1: Semiconductor Core =====
    "Si": {
        "tier": "T1_semiconductor",
        "sg": 227, "a": 5.431, "species": ["Si"],
        "positions": [[0, 0, 0]],
    },
    "Ge": {
        "tier": "T1_semiconductor",
        "sg": 227, "a": 5.658, "species": ["Ge"],
        "positions": [[0, 0, 0]],
    },
    "GaAs": {
        "tier": "T1_semiconductor",
        "sg": 216, "a": 5.653, "species": ["Ga", "As"],
        "positions": [[0, 0, 0], [0.25, 0.25, 0.25]],
    },
    "GaN": {
        "tier": "T1_semiconductor",
        "sg": 186, "a": 3.189, "c": 5.185, "hexagonal": True,
        "species": ["Ga", "N"], "positions": [[1/3, 2/3, 0], [1/3, 2/3, 0.375]],
    },
    "SiC": {
        "tier": "T1_semiconductor",
        "sg": 216, "a": 4.359, "species": ["Si", "C"],
        "positions": [[0, 0, 0], [0.25, 0.25, 0.25]],
    },
    "ZnO": {
        "tier": "T1_semiconductor",
        "sg": 186, "a": 3.250, "c": 5.207, "hexagonal": True,
        "species": ["Zn", "O"], "positions": [[1/3, 2/3, 0], [1/3, 2/3, 0.382]],
    },
    "AlN": {
        "tier": "T1_semiconductor",
        "sg": 186, "a": 3.111, "c": 4.981, "hexagonal": True,
        "species": ["Al", "N"], "positions": [[1/3, 2/3, 0], [1/3, 2/3, 0.382]],
    },
    "SiO2": {
        "tier": "T1_semiconductor",
        "sg": 152, "a": 4.913, "c": 5.405, "hexagonal": True,
        "species": ["Si", "O"], "positions": [[0.465, 0, 0.3333], [0.415, 0.272, 0.120]],
    },
    "Si3N4": {
        "tier": "T1_semiconductor",
        "sg": 176, "a": 7.595, "c": 2.902, "hexagonal": True,
        "species": ["Si", "N"],
        "positions": [[0.173, 0.766, 0.25], [0.333, 0.667, 0.25]],
    },

    # ===== Tier 2: High-k Dielectrics & Oxides =====
    "HfO2": {
        "tier": "T2_dielectrics",
        "sg": 14, "a": 5.116, "b": 5.172, "c": 5.295, "beta": 99.4,
        "species": ["Hf", "O"], "positions": [[0.275, 0.039, 0.208], [0.070, 0.336, 0.344]],
    },
    "Al2O3": {
        "tier": "T2_dielectrics",
        "sg": 167, "a": 4.759, "c": 12.992, "hexagonal": True,
        "species": ["Al", "O"], "positions": [[0, 0, 0.3522], [0.306, 0, 0.25]],
    },
    "ZrO2": {
        "tier": "T2_dielectrics",
        "sg": 14, "a": 5.150, "b": 5.208, "c": 5.317, "beta": 99.2,
        "species": ["Zr", "O"], "positions": [[0.275, 0.040, 0.208], [0.070, 0.336, 0.344]],
    },
    "TiO2_rutile": {
        "tier": "T2_dielectrics",
        "sg": 136, "a": 4.594, "c": 2.959,
        "species": ["Ti", "O"], "positions": [[0, 0, 0], [0.305, 0.305, 0]],
    },
    "Y2O3": {
        "tier": "T2_dielectrics",
        "sg": 206, "a": 10.604,
        "species": ["Y", "Y", "O"],
        "positions": [[0.25, 0.25, 0.25], [0.466, 0, 0.25], [0.391, 0.152, 0.381]],
    },
    "La2O3": {
        "tier": "T2_dielectrics",
        "sg": 164, "a": 3.937, "c": 6.129, "hexagonal": True,
        "species": ["La", "O"], "positions": [[0, 0, 0.25], [1/3, 2/3, 0.647]],
    },
    "GeO2": {
        "tier": "T2_dielectrics",
        "sg": 152, "a": 4.987, "c": 5.652, "hexagonal": True,
        "species": ["Ge", "O"], "positions": [[0.451, 0, 0.3333], [0.397, 0.302, 0.107]],
    },
    "Ta2O5": {
        "tier": "T2_dielectrics",
        "sg": 57, "a": 6.198, "b": 29.890, "c": 3.884,
        "species": ["Ta", "Ta", "O", "O", "O"],
        "positions": [
            [0.070, 0.175, 0.25], [0.344, 0.090, 0.25],
            [0.226, 0.400, 0.25], [0.121, 0.250, 0.25], [0.419, 0.333, 0.25],
        ],
    },

    # ===== Tier 3: Metals & Conductors =====
    "Cu": {
        "tier": "T3_metals",
        "sg": 225, "a": 3.615, "species": ["Cu"],
        "positions": [[0, 0, 0]],
    },
    "Al": {
        "tier": "T3_metals",
        "sg": 225, "a": 4.050, "species": ["Al"],
        "positions": [[0, 0, 0]],
    },
    "W": {
        "tier": "T3_metals",
        "sg": 229, "a": 3.165, "species": ["W"],
        "positions": [[0, 0, 0]],
    },
    "Ti": {
        "tier": "T3_metals",
        "sg": 194, "a": 2.951, "c": 4.686, "hexagonal": True,
        "species": ["Ti"], "positions": [[1/3, 2/3, 0.25]],
    },
    "Ni": {
        "tier": "T3_metals",
        "sg": 225, "a": 3.524, "species": ["Ni"],
        "positions": [[0, 0, 0]],
    },
    "Pt": {
        "tier": "T3_metals",
        "sg": 225, "a": 3.924, "species": ["Pt"],
        "positions": [[0, 0, 0]],
    },
    "Au": {
        "tier": "T3_metals",
        "sg": 225, "a": 4.078, "species": ["Au"],
        "positions": [[0, 0, 0]],
    },
    "Ag": {
        "tier": "T3_metals",
        "sg": 225, "a": 4.086, "species": ["Ag"],
        "positions": [[0, 0, 0]],
    },
    "TiN": {
        "tier": "T3_metals",
        "sg": 225, "a": 4.240, "species": ["Ti", "N"],
        "positions": [[0, 0, 0], [0.5, 0.5, 0.5]],
    },
    "TaN": {
        "tier": "T3_metals",
        "sg": 225, "a": 4.390, "species": ["Ta", "N"],
        "positions": [[0, 0, 0], [0.5, 0.5, 0.5]],
    },
    "WN": {
        "tier": "T3_metals",
        "sg": 225, "a": 4.130, "species": ["W", "N"],
        "positions": [[0, 0, 0], [0.5, 0.5, 0.5]],
    },

    # ===== Tier 4: Glasses & Battery Materials =====
    "B2O3": {
        "tier": "T4_glasses",
        "sg": 152, "a": 4.336, "c": 8.340, "hexagonal": True,
        "species": ["B", "O"],
        "positions": [[0.546, 0, 1/3], [0.147, 0.310, 0.25]],
    },
    "MgO": {
        "tier": "T4_glasses",
        "sg": 225, "a": 4.212, "species": ["Mg", "O"],
        "positions": [[0, 0, 0], [0.5, 0.5, 0.5]],
    },
    "CaO": {
        "tier": "T4_glasses",
        "sg": 225, "a": 4.811, "species": ["Ca", "O"],
        "positions": [[0, 0, 0], [0.5, 0.5, 0.5]],
    },
    "Li2O": {
        "tier": "T4_glasses",
        "sg": 225, "a": 4.611, "species": ["Li", "O"],
        "positions": [[0.25, 0.25, 0.25], [0, 0, 0]],
    },
    "P2O5": {
        "tier": "T4_glasses",
        "sg": 62, "a": 9.193, "b": 4.890, "c": 7.162,
        "species": ["P", "O"],
        "positions": [[0.103, 0.138, 0.261], [0.365, 0.141, 0.400]],
    },
    "Na2SiO3": {
        "tier": "T4_glasses",
        "sg": 14, "a": 10.480, "b": 6.091, "c": 4.820, "beta": 90.0,
        "species": ["Na", "Si", "O"],
        "positions": [[0.277, 0.060, 0.680], [0.188, 0.589, 0.396], [0.429, 0.338, 0.264]],
    },
}


def build_lattice(entry):
    """Build a Lattice from entry parameters. Supports cubic, tetragonal, hexagonal, orthorhombic, monoclinic."""
    a = entry["a"]
    b = entry.get("b", a)
    c = entry.get("c", a)
    alpha = entry.get("alpha", 90)
    beta = entry.get("beta", 90)
    gamma = entry.get("gamma", 90)

    if entry.get("hexagonal"):
        # Hexagonal: a=b, alpha=beta=90, gamma=120
        return Lattice.from_parameters(a, a, c, 90, 90, 120)
    return Lattice.from_parameters(a, b, c, alpha, beta, gamma)


def make_supercell(structure, target_atoms=80, max_atoms=200):
    """Replicate to reach ~target_atoms, but never exceed max_atoms."""
    n = len(structure)
    rep = max(1, int(np.ceil((target_atoms / n) ** (1/3))))
    result = structure * [rep, rep, rep]
    if len(result) > max_atoms:
        # Step down: try 1x1x1, 2x2x1, etc.
        for rx in range(rep, 0, -1):
            for ry in range(rep, 0, -1):
                for rz in range(rep, 0, -1):
                    result = structure * [rx, ry, rz]
                    if len(result) <= max_atoms:
                        return result
    return result


def generate_all():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    tiers = {}

    for name, entry in sorted(CRYSTAL_DB.items()):
        tier = entry["tier"]
        lattice = build_lattice(entry)

        try:
            structure = Structure.from_spacegroup(
                entry["sg"], lattice,
                entry["species"], entry["positions"],
            )
        except Exception as e:
            print(f"  [ERROR] {name}: {e}")
            continue

        structure = make_supercell(structure, 150)

        out_dir = OUT_DIR / tier / name
        out_dir.mkdir(parents=True, exist_ok=True)
        structure.to(filename=str(out_dir / "POSCAR"), fmt="poscar")

        n = len(structure)
        d = structure.density
        f = structure.composition.reduced_formula
        print(f"  [{tier}] {name}: {n} atoms, {f}, {d:.2f} g/cm³")
        tiers.setdefault(tier, []).append(name)

    # Summary
    print(f"\n{'='*60}")
    total = 0
    for tier in sorted(tiers):
        comps = tiers[tier]
        print(f"  {tier}: {len(comps)} compositions — {', '.join(comps)}")
        total += len(comps)
    print(f"  Total: {total} compositions")
    print(f"\nAll POSCARs written to {OUT_DIR}")


if __name__ == "__main__":
    generate_all()
