"""
structure_library.py - Index and query the structure library.

Scans the project's CIF directories, categorizes each structure
(crystal/amorphous/composite), and provides a query interface for:

- Finding structures by composition (e.g., "SiO2")
- Finding structures by type (crystal, amorphous)
- Finding structures by keywords (e.g., "oxide", "perovskite")
- Getting a structure ready for use in generation

This is the foundation for the generation pipeline: amorphous structures
come from the library rather than generative models.
"""

import os
import re
import numpy as np
from pathlib import Path
from dataclasses import dataclass, field
from typing import Optional
from pymatgen.core import Structure
from structure_loader import load_single_cif, load_cif_directory


@dataclass
class LibraryEntry:
    """A single structure entry in the library."""
    name: str
    filepath: str
    composition: str
    structure_type: str
    crystal_system: Optional[str] = None
    spacegroup_number: Optional[int] = None
    spacegroup_symbol: Optional[str] = None
    mineral_name: Optional[str] = None
    prototype: Optional[str] = None
    n_atoms: int = 0
    density: float = 0.0
    keywords: list = field(default_factory=list)
    category: str = ""


class StructureLibrary:
    """Index and query available CIF structures."""

    def __init__(self, project_root=None):
        if project_root is None:
            project_root = Path(__file__).resolve().parent.parent
        self.project_root = Path(project_root)
        self.entries = []
        self._by_composition = {}
        self._by_type = {}
        self._by_keyword = {}
        self._indexed = False

    def index(self):
        """Scan all known CIF directories and build the index."""
        self.entries = []
        cif_dir = self.project_root / "CIF" / "CIF"
        if cif_dir.exists():
            self._scan_directory(cif_dir, category="curated")
        hj_dir = self.project_root / "Heterojunctions"
        if hj_dir.exists():
            self._scan_directory(hj_dir, category="heterojunction")
        ms_dir = self.project_root / "MS-Structures"
        if ms_dir.exists():
            for subdir in ms_dir.iterdir():
                if subdir.is_dir():
                    self._scan_directory(subdir, category=subdir.name)
        self._rebuild_indices()
        self._indexed = True

    def _scan_directory(self, directory, category=""):
        """Scan a directory for CIF files and add entries."""
        cif_files = list(Path(directory).rglob("*.cif"))
        for cif_path in sorted(cif_files):
            name = cif_path.stem
            try:
                structure = Structure.from_file(str(cif_path))
                entry = self._make_entry(name, str(cif_path), structure, category)
                self.entries.append(entry)
            except Exception:
                pass

    def _make_entry(self, name, filepath, structure, category):
        """Create a LibraryEntry from a pymatgen Structure."""
        composition = structure.composition.reduced_formula
        structure_type = self._classify_type(name, structure, category)
        crystal_system = None
        sg_number = None
        sg_symbol = None
        mineral = None
        prototype = None

        if structure_type == "crystal":
            try:
                import spglib
                lattice = structure.lattice.matrix
                positions = [site.frac_coords for site in structure]
                numbers = [site.specie.Z for site in structure]
                dataset = spglib.get_symmetry_dataset(
                    (lattice, positions, numbers), symprec=0.1)
                if dataset is not None:
                    sg_number = dataset.number
                    sg_symbol = dataset.international
                    if sg_number <= 2:
                        crystal_system = "triclinic"
                    elif sg_number <= 15:
                        crystal_system = "monoclinic"
                    elif sg_number <= 74:
                        crystal_system = "orthorhombic"
                    elif sg_number <= 142:
                        crystal_system = "tetragonal"
                    elif sg_number <= 167:
                        crystal_system = "trigonal"
                    elif sg_number <= 194:
                        crystal_system = "hexagonal"
                    else:
                        crystal_system = "cubic"
            except Exception:
                pass

        if sg_number is not None:
            try:
                from mineral_names import lookup_mineral_name
                info = lookup_mineral_name(composition, sg_number)
                mineral = info.get('mineral')
                prototype = info.get('prototype')
            except Exception:
                pass

        keywords = self._extract_keywords(name, composition, category,
                                           crystal_system, mineral, prototype)
        return LibraryEntry(
            name=name, filepath=filepath, composition=composition,
            structure_type=structure_type, crystal_system=crystal_system,
            spacegroup_number=sg_number, spacegroup_symbol=sg_symbol,
            mineral_name=mineral, prototype=prototype,
            n_atoms=len(structure), density=float(structure.density),
            keywords=keywords, category=category,
        )

    def _classify_type(self, name, structure, category):
        """Classify a structure as crystal, amorphous, or composite."""
        lower_name = name.lower()
        if 'amorphous' in lower_name or 'a-' in lower_name or 'glass' in lower_name:
            return 'amorphous'
        if category == 'heterojunction' or 'heterojunction' in lower_name:
            return 'composite'
        if category == 'glasses':
            return 'amorphous'
        if 'gaa' in lower_name:
            return 'composite'
        try:
            import spglib
            lattice = structure.lattice.matrix
            positions = [site.frac_coords for site in structure]
            numbers = [site.specie.Z for site in structure]
            dataset = spglib.get_symmetry_dataset(
                (lattice, positions, numbers), symprec=0.1)
            if dataset is not None and dataset.number > 1:
                return 'crystal'
        except Exception:
            pass
        if len(structure) > 50:
            return 'amorphous'
        return 'crystal'

    def _extract_keywords(self, name, composition, category,
                          crystal_system, mineral, prototype):
        """Build searchable keywords for an entry."""
        keywords = set()
        keywords.add(name.lower())
        for part in name.replace('-', ' ').replace('_', ' ').split():
            keywords.add(part.lower())
        keywords.add(composition.lower())
        elements = re.findall(r'[A-Z][a-z]?', composition)
        for el in elements:
            keywords.add(el.lower())
        keywords.add(category.lower())
        if crystal_system:
            keywords.add(crystal_system.lower())
        if mineral:
            keywords.add(mineral.lower())
        if prototype:
            keywords.add(prototype.lower())
        if 'O' in elements:
            keywords.add('oxide')
        if 'N' in elements:
            keywords.add('nitride')
        if len(elements) == 1:
            keywords.add('element')
            keywords.add('metal')
        elif len(elements) >= 3:
            keywords.add('compound')
        return list(keywords)

    def _rebuild_indices(self):
        """Rebuild lookup indices from entries."""
        self._by_composition = {}
        self._by_type = {}
        self._by_keyword = {}
        for entry in self.entries:
            self._by_composition.setdefault(entry.composition, []).append(entry)
            self._by_type.setdefault(entry.structure_type, []).append(entry)
            for kw in entry.keywords:
                self._by_keyword.setdefault(kw.lower(), []).append(entry)

    def search(self, query=None, composition=None,
               structure_type=None, crystal_system=None, category=None):
        """Search the library with flexible filters (AND logic)."""
        results = self.entries[:]
        if composition:
            comp_ids = set(id(e) for e in self._by_composition.get(composition, []))
            results = [e for e in results if id(e) in comp_ids]
        if structure_type:
            type_ids = set(id(e) for e in self._by_type.get(structure_type, []))
            results = [e for e in results if id(e) in type_ids]
        if crystal_system:
            cs_ids = set(id(e) for e in self.entries if e.crystal_system == crystal_system)
            results = [e for e in results if id(e) in cs_ids]
        if category:
            cat_ids = set(id(e) for e in self.entries if e.category == category)
            results = [e for e in results if id(e) in cat_ids]
        if query:
            query_lower = query.lower()
            kw_ids = set()
            for kw, kentries in self._by_keyword.items():
                if query_lower in kw:
                    kw_ids.update(id(e) for e in kentries)
            if kw_ids:
                results = [e for e in results if id(e) in kw_ids]
        return sorted(results, key=lambda e: e.name)

    def get_crystal(self, composition, spacegroup=None):
        """Find a crystal structure matching composition."""
        candidates = self._by_composition.get(composition, [])
        crystals = [e for e in candidates if e.structure_type == 'crystal']
        if spacegroup is not None:
            crystals = [e for e in crystals if e.spacegroup_number == spacegroup]
        return crystals[0] if crystals else None

    def get_amorphous(self, composition):
        """Find an amorphous structure matching composition."""
        candidates = self._by_composition.get(composition, [])
        amorphous = [e for e in candidates if e.structure_type == 'amorphous']
        return amorphous[0] if amorphous else None

    def get_structure(self, entry):
        """Load the pymatgen Structure for a library entry."""
        return Structure.from_file(entry.filepath)

    def list_compositions(self, structure_type=None):
        """List all available compositions, optionally filtered by type."""
        if structure_type:
            comps = set()
            for entry in self._by_type.get(structure_type, []):
                comps.add(entry.composition)
            return sorted(comps)
        return sorted(self._by_composition.keys())

    def list_amorphous(self):
        """List all amorphous structures in the library."""
        return self._by_type.get('amorphous', [])

    def list_crystals(self, composition=None):
        """List all crystal structures, optionally filtered by composition."""
        crystals = self._by_type.get('crystal', [])
        if composition:
            crystals = [e for e in crystals if e.composition == composition]
        return crystals

    def summary(self):
        """Return a summary of the library contents."""
        lines = []
        lines.append("Structure Library: %d entries" % len(self.entries))
        for stype in ['crystal', 'amorphous', 'composite']:
            n = len(self._by_type.get(stype, []))
            if n > 0:
                lines.append("  %s: %d" % (stype, n))
        categories = {}
        for e in self.entries:
            categories[e.category] = categories.get(e.category, 0) + 1
        if categories:
            lines.append("  Categories:")
            for cat, count in sorted(categories.items()):
                lines.append("    %s: %d" % (cat, count))
        lines.append("  Unique compositions: %d" % len(self._by_composition))
        amorphous = self.list_amorphous()
        if amorphous:
            lines.append("  Amorphous structures available:")
            for e in amorphous:
                lines.append("    %s (%s, %d atoms)" % (e.name, e.composition, e.n_atoms))
        return '\n'.join(lines)


if __name__ == "__main__":
    library = StructureLibrary()
    library.index()
    print(library.summary())
    print("\n--- Search: oxide ---")
    results = library.search(query="oxide")
    for r in results[:10]:
        print("  %s: %s (%s)" % (r.name, r.composition, r.structure_type))
    print("\n--- Amorphous structures ---")
    for e in library.list_amorphous():
        print("  %s: %s (%d atoms, %.1f g/cm3)" % (
            e.name, e.composition, e.n_atoms, e.density))
    print("\n--- Crystal HfO2 ---")
    entry = library.get_crystal("HfO2")
    if entry:
        print("  Found: %s, sg#%d %s" % (
            entry.name, entry.spacegroup_number or 0, entry.spacegroup_symbol or ""))
    print("\n--- All compositions ---")
    for comp in library.list_compositions():
        types = set(e.structure_type for e in library._by_composition.get(comp, []))
        print("  %s: %s" % (comp, ', '.join(sorted(types))))
