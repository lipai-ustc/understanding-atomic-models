"""
structure_loader.py — Load CIF files into structured data for analysis.

Reads all CIF files from a directory, parses them using pymatgen,
and returns a dictionary of StructureData objects that preserve
lattice, coordinates, species, and PBC info.
"""

import os
import numpy as np
from pymatgen.core import Structure, Lattice
from pathlib import Path


class StructureData:
    """Container for a parsed atomic structure with convenience methods."""

    def __init__(self, name: str, structure: Structure, filepath: str):
        self.name = name
        self.structure = structure
        self.filepath = filepath
        self.lattice = structure.lattice
        self.species = [site.specie.symbol for site in structure]
        self.coords = np.array([site.coords for site in structure])  # Cartesian
        self.frac_coords = np.array([site.frac_coords for site in structure])
        self.n_atoms = len(structure)
        self.composition = structure.composition
        self.volume = structure.volume
        self.density = structure.density

    def __repr__(self):
        return f"StructureData('{self.name}', {self.n_atoms} atoms, {self.composition})"

    def get_cell_vectors(self):
        """Return lattice vectors as (3, 3) array — rows are a, b, c."""
        return np.array(self.lattice.matrix)

    def get_cell_lengths(self):
        """Return [a, b, c] lengths."""
        return self.lattice.abc

    def get_cell_angles(self):
        """Return [alpha, beta, gamma] in degrees."""
        return self.lattice.angles

    def get_pbc(self):
        """Return (3,) bool array — True for periodic direction."""
        return np.array(self.structure.pbc)

    def is_triclinic(self):
        angles = self.get_cell_angles()
        return not np.allclose(angles, [90, 90, 90], atol=1.0)

    def get_unique_species(self):
        """Return list of unique element symbols."""
        return sorted(set(self.species))

    def get_species_counts(self):
        """Return dict of element -> count."""
        return {s: self.species.count(s) for s in self.get_unique_species()}


def load_cif_directory(directory: str) -> dict[str, StructureData]:
    """Load all CIF files from a directory into StructureData objects."""
    structures = {}
    cif_dir = Path(directory)

    # Find all .cif files (handle nested directories)
    cif_files = list(cif_dir.rglob("*.cif"))

    for cif_path in sorted(cif_files):
        name = cif_path.stem  # filename without .cif
        try:
            structure = Structure.from_file(str(cif_path))
            structures[name] = StructureData(name, structure, str(cif_path))
        except Exception as e:
            print(f"Warning: Failed to load {cif_path}: {e}")

    return structures


def load_single_cif(filepath: str) -> StructureData:
    """Load a single CIF file."""
    path = Path(filepath)
    structure = Structure.from_file(str(path))
    return StructureData(path.stem, structure, str(path))


if __name__ == "__main__":
    import sys
    from pathlib import Path
    # Default to the CIF directory relative to this project
    project_root = Path(__file__).resolve().parent.parent
    cif_dir = project_root / "CIF" / "CIF"
    if len(sys.argv) > 1:
        cif_dir = sys.argv[1]
    structures = load_cif_directory(str(cif_dir))
    for name, sd in structures.items():
        print(f"{name}: {sd.n_atoms} atoms, {sd.composition}, "
              f"cell={sd.get_cell_lengths()}, angles={sd.get_cell_angles()}")
