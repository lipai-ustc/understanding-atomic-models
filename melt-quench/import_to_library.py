#!/usr/bin/env python3
"""
import_to_library.py — After melt-quench runs complete, copy amorphous CIFs
into MS-Structures/ and rebuild the library index.

Finds all melt_quench_output/seed_*/amorphous.cif files and copies them to
MS-Structures/Amorphous-Generated/<composition>/ with descriptive names.

Usage:
    python import_to_library.py              # dry-run: list what would be copied
    python import_to_library.py --copy       # actually copy and rebuild index
"""

import os, sys, shutil, argparse
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
SRC = PROJECT_ROOT / "src"
sys.path.insert(0, str(SRC))

STRUCT_DIR = Path(__file__).resolve().parent / "structures"
DEST_DIR = PROJECT_ROOT / "MS-Structures" / "Amorphous-Generated"


def find_generated():
    """Yield (composition, tier, seed, cif_path) for each generated amorphous CIF."""
    for tier_dir in sorted(STRUCT_DIR.iterdir()):
        if not tier_dir.is_dir():
            continue
        for comp_dir in sorted(tier_dir.iterdir()):
            if not comp_dir.is_dir():
                continue
            mq_dir = comp_dir / "melt_quench_output"
            if not mq_dir.exists():
                continue
            for seed_dir in sorted(mq_dir.iterdir()):
                cif = seed_dir / "amorphous.cif"
                if cif.exists():
                    yield comp_dir.name, tier_dir.name, seed_dir.name, cif


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--copy", action="store_true", help="Actually copy files")
    args = parser.parse_args()

    found = list(find_generated())
    if not found:
        print("No amorphous CIFs found. Run melt-quench first.")
        return

    print(f"Found {len(found)} amorphous CIFs:")
    by_comp = {}
    for comp, tier, seed, path in found:
        by_comp.setdefault(comp, []).append((seed, path))

    for comp in sorted(by_comp):
        seeds = by_comp[comp]
        print(f"  {comp}: {len(seeds)} realizations — {', '.join(s for s, _ in seeds)}")

    if args.copy:
        for comp, tier, seed, cif_path in found:
            dest = DEST_DIR / comp
            dest.mkdir(parents=True, exist_ok=True)
            out_name = f"{comp}_amorphous_{seed}.cif"
            shutil.copy2(cif_path, dest / out_name)
            print(f"  Copied: {dest / out_name}")

        # Rebuild library
        from structure_library import StructureLibrary
        lib = StructureLibrary()
        lib.index()
        print(f"\nLibrary rebuilt: {len(lib.entries)} total entries")
        amorph = [e for e in lib.entries if e.structure_type == 'amorphous']
        print(f"  Amorphous: {len(amorph)} entries")
        gen = [e for e in amorph if 'Amorphous-Generated' in e.filepath]
        print(f"  Generated: {len(gen)} entries")
    else:
        print(f"\n(Dry run — use --copy to actually copy and rebuild library)")
        print(f"Dest: {DEST_DIR}")


if __name__ == "__main__":
    main()
