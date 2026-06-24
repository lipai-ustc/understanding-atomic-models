"""
api.py - Unified API for understanding and generating atomic structures.

Provides two main entry points:
  understand(structure) -> StructureDescription
  generate(spec) -> Structure

These tie together all the modules in the pipeline into a clean, documented
interface that can be used programmatically or as a foundation for a web API.
"""

import numpy as np
from dataclasses import dataclass, field
from typing import Optional, Union
from pymatgen.core import Structure

# Import all pipeline modules
from structure_loader import StructureData, load_single_cif
from structure_segmenter import (
    segment_and_describe, label_atoms, infer_bonding_type_en
)
from structure_classifier import (
    describe_structure, adaptive_cutoff, classify_local_environment,
    infer_bonding_type, STRUCTURE_TYPES
)
from structure_library import StructureLibrary
from structure_generator import (
    generate_crystal, generate_amorphous, generate_heterojunction,
    generate_nanostructure,
    CrystalSpec, AmorphousSpec, HeterojunctionSpec, NanostructureSpec, SheetSpec,
    generate_crystal, generate_amorphous, generate_heterojunction,
    generate_nanostructure, generate_sheet,
    quick_crystal, quick_amorphous, quick_heterojunction,
    quick_nanoparticle, quick_nanowire, quick_gaa,
)


@dataclass
class RegionDescription:
    """Description of one region in a segmented structure."""
    compound: str
    n_atoms: int
    shape: str
    crystallinity: str
    composition: dict
    cn_mean: float
    cn_std: float
    indices: list = field(default_factory=list)


@dataclass
class StructureDescription:
    """Complete semantic description of an atomic structure."""
    # Basic info
    name: str
    composition: str
    n_atoms: int
    classification: str  # 'bulk_crystal', 'amorphous', 'surface_or_slab', 'composite'
    structure_type: str  # e.g., 'diamond-cubic Si', 'amorphous-SiO2'

    # Symmetry
    spacegroup_number: Optional[int] = None
    spacegroup_symbol: Optional[str] = None
    crystal_system: Optional[str] = None

    # Local environment
    bonding_type: str = 'unknown'
    local_env: dict = field(default_factory=dict)

    # Segmentation
    regions: list = field(default_factory=list)
    n_regions: int = 0

    # Shape
    overall_shape: str = 'unknown'

    # Human-readable
    description: str = ''
    key_features: list = field(default_factory=list)

    # Raw data
    raw_analysis: dict = field(default_factory=dict)


def understand(structure_input, name: str = None, lang: str = 'zh') -> StructureDescription:
    """
    Analyze a structure and produce a complete semantic description.

    Args:
        structure_input: Can be one of:
            - pymatgen Structure object
            - StructureData object
            - file path string (CIF/POSCAR/etc.)
    Returns:
        StructureDescription with full analysis
    """
    # Normalize input
    if isinstance(structure_input, str):
        sd = load_single_cif(structure_input)
        structure = sd.structure
        if name is None:
            name = sd.name
    elif isinstance(structure_input, StructureData):
        structure = structure_input.structure
        if name is None:
            name = structure_input.name
    elif isinstance(structure_input, Structure):
        structure = structure_input
        if name is None:
            name = structure.composition.reduced_formula
    else:
        raise TypeError("Expected Structure, StructureData, or file path, got %s" %
                        type(structure_input))

    # Step 1: Basic classification (crystal/amorphous/surface)
    basic_result = describe_structure(
        StructureData(name or 'unknown', structure, ''), lang=lang)

    classification = basic_result['classification']
    structure_type = basic_result.get('structure_type', 'unknown')

    # Step 2: Segmentation (works for all structure types)
    segmentation = segment_and_describe(structure)

    # Step 3: Bonding type (electronegativity-based)
    bonding = infer_bonding_type_en(structure)

    # Step 4: Shape analysis (for the overall structure)
    try:
        from shape_recognizer import analyze_structure_shapes
        shape_result = analyze_structure_shapes(structure)
        overall_shape = shape_result['overall_class']
    except Exception:
        overall_shape = 'unknown'

    # Build region descriptions
    regions = []
    for r in segmentation['regions']:
        regions.append(RegionDescription(
            compound=r['compound'],
            n_atoms=r['n_atoms'],
            shape=r.get('shape', 'unknown'),
            crystallinity=r.get('crystallinity', 'unknown'),
            composition=r.get('composition', {}),
            cn_mean=r.get('cn_mean', 0),
            cn_std=r.get('cn_std', 0),
            indices=r.get('indices', []),
        ))

    # Build human-readable description
    desc_parts = _build_description(
        classification, structure_type, basic_result,
        bonding, regions, overall_shape, lang=lang)

    # Key features
    features = _extract_key_features(
        classification, basic_result, bonding, regions, overall_shape, lang=lang)

    return StructureDescription(
        name=name or 'unknown',
        composition=basic_result['composition'],
        n_atoms=basic_result['n_atoms'],
        classification=classification,
        structure_type=structure_type,
        spacegroup_number=basic_result['spacegroup'].get('spacegroup_number'),
        spacegroup_symbol=basic_result['spacegroup'].get('spacegroup_symbol'),
        crystal_system=basic_result['spacegroup'].get('crystal_system'),
        bonding_type=bonding,
        local_env=basic_result.get('local_env', {}),
        regions=regions,
        n_regions=len(regions),
        overall_shape=overall_shape,
        description=desc_parts,
        key_features=features,
        raw_analysis={
            'basic': basic_result,
            'segmentation': segmentation,
        },
    )


def generate(spec) -> dict:
    """
    Generate a structure from a specification.

    Args:
        spec: One of CrystalSpec, AmorphousSpec, HeterojunctionSpec,
              NanostructureSpec, or SheetSpec

    Returns:
        dict with 'structure' (pymatgen Structure) and 'info' (generation metadata)
    """
    if isinstance(spec, CrystalSpec):
        structure = generate_crystal(spec)
        return {
            'structure': structure,
            'info': {
                'type': 'crystal',
                'composition': spec.composition,
                'prototype': spec.prototype or 'auto',
                'n_atoms': len(structure),
            }
        }

    elif isinstance(spec, AmorphousSpec):
        structure = generate_amorphous(spec)
        return {
            'structure': structure,
            'info': {
                'type': 'amorphous',
                'composition': spec.composition,
                'source': spec.source,
                'n_atoms': len(structure),
            }
        }

    elif isinstance(spec, HeterojunctionSpec):
        return generate_heterojunction(spec)

    elif isinstance(spec, NanostructureSpec):
        return generate_nanostructure(spec)

    elif isinstance(spec, SheetSpec):
        return generate_sheet(spec)

    else:
        raise TypeError("Unknown spec type: %s" % type(spec))


def understand_and_describe(structure_input, name: str = None) -> str:
    """
    One-step: analyze a structure and return a human-readable description.
    """
    desc = understand(structure_input, name=name)
    return desc.description


# ---- Internal helpers ----

def _build_description(classification, structure_type, basic_result,
                        bonding, regions, overall_shape, lang='en'):
    """Build a human-readable description string."""
    _en = (lang == 'en')
    parts = []

    if classification == 'bulk_crystal':
        sg_sym = basic_result['spacegroup'].get('spacegroup_symbol', '?')
        sg_num = basic_result['spacegroup'].get('spacegroup_number', 0)
        parts.append(("Bulk crystal" if _en else "体相晶体") + ": %s (%s, sg#%d)" % (structure_type, sg_sym, sg_num))
        parts.append(("Bonding" if _en else "成键") + ": %s" % bonding)

        if len(regions) == 1:
            r = regions[0]
            parts.append(("Single phase" if _en else "单相") + ": %s (%d %s)" % (r.compound, r.n_atoms, "atoms" if _en else "个原子"))
        else:
            parts.append(("%d regions" if _en else "%d 个区域") % len(regions))
            for r in regions:
                parts.append("  %s: %d %s, %s, %s" % (
                    r.compound, r.n_atoms, "atoms" if _en else "个原子", r.shape, r.crystallinity))

    elif classification == 'amorphous':
        comp = basic_result['composition']
        parts.append(("Amorphous" if _en else "非晶") + ": %s" % comp)
        parts.append("No long-range order" if _en else "无长程有序")
        parts.append(("Bonding" if _en else "成键") + ": %s" % bonding)

        if len(regions) == 1:
            r = regions[0]
            parts.append("CN=%.1f (std=%.2f)" % (r.cn_mean, r.cn_std))
        else:
            for r in regions:
                parts.append("  %s: %d %s, CN=%.1f" % (r.compound, r.n_atoms, "atoms" if _en else "个原子", r.cn_mean))

    elif classification == 'surface_or_slab':
        parts.append("Surface/slab structure" if _en else "表面/板结构")
        parts.append(("Overall shape" if _en else "整体形状") + ": %s" % overall_shape)

        for r in regions:
            parts.append("  %s: %d %s, %s, %s" % (
                r.compound, r.n_atoms, "atoms" if _en else "个原子", r.shape, r.crystallinity))

    else:
        parts.append(("Structure" if _en else "结构") + ": %s" % structure_type)
        parts.append(("Classification" if _en else "分类") + ": %s" % classification)
        parts.append(("Shape" if _en else "形状") + ": %s" % overall_shape)
        parts.append(("Bonding" if _en else "成键") + ": %s" % bonding)
        parts.append(("%d regions" if _en else "%d 个区域") % len(regions))
        for r in regions:
            parts.append("  %s: %d %s, %s, %s" % (
                r.compound, r.n_atoms, "atoms" if _en else "个原子", r.shape, r.crystallinity))

    return '. '.join(parts)


def _extract_key_features(classification, basic_result, bonding, regions, overall_shape, lang='en'):
    """Extract key features worth highlighting."""
    _en = (lang == 'en')
    features = []

    if classification == 'bulk_crystal':
        sym_ops = basic_result['spacegroup'].get('symmetry_operations', 0)
        if sym_ops > 48:
            features.append(("High symmetry (%d operations)" if _en else "高对称性 (%d 个对称操作)") % sym_ops)

        for sp, env in basic_result.get('local_env', {}).items():
            if env.get('q_tet_mean', 0) > 0.9:
                features.append(("%s has near-ideal tetrahedral coordination" if _en else "%s 具有近理想四面体配位") % sp)
            elif env.get('q_oct_mean', 0) > 0.8:
                features.append(("%s has near-ideal octahedral coordination" if _en else "%s 具有近理想八面体配位") % sp)
            if env.get('coordination_std', 0) > 0.5:
                features.append(("%s has mixed coordination environments" if _en else "%s 具有混合配位环境") % sp)

    elif classification == 'amorphous':
        for r in regions:
            if r.cn_std > 0.3:
                features.append(("%s has disordered coordination (CN std=%.2f)" if _en else "%s 具有无序配位 (CN std=%.2f)") % (
                    r.compound, r.cn_std))

    if len(regions) > 1:
        features.append(("Multi-region structure with %d distinct phases" if _en else "多区域结构，含 %d 个不同相") % len(regions))
        crystal_regions = [r for r in regions if r.crystallinity == 'crystalline']
        amorphous_regions = [r for r in regions if r.crystallinity == 'amorphous']
        if crystal_regions and amorphous_regions:
            features.append("Contains both crystalline and amorphous regions" if _en else "同时包含晶态和非晶区域")

    if overall_shape not in ('unknown', 'irregular'):
        features.append(("Overall shape" if _en else "整体形状") + ": %s" % overall_shape)

    return features


if __name__ == "__main__":
    import warnings
    warnings.filterwarnings('ignore')
    from pathlib import Path

    project_root = Path(__file__).resolve().parent.parent
    cif_dir = project_root / "CIF" / "CIF"

    # ===== UNDERSTAND: analyze existing structures =====
    print("=" * 60)
    print("UNDERSTAND: Analyzing structures")
    print("=" * 60)

    from structure_loader import load_cif_directory
    structures = load_cif_directory(str(cif_dir))

    # Test on a few representative structures
    test_names = ['diamond-Si', 'amorphous-SiO2-mp-1244945', 'rock-salt-TiN',
                  'zincblende-GaAs', 'monoclinic-HfO2']

    for name in test_names:
        if name not in structures:
            continue
        print("\n--- %s ---" % name)
        desc = understand(structures[name])
        print("  Classification: %s" % desc.classification)
        print("  Type: %s" % desc.structure_type)
        print("  Bonding: %s" % desc.bonding_type)
        print("  Regions: %d" % desc.n_regions)
        print("  Shape: %s" % desc.overall_shape)
        if desc.key_features:
            print("  Features: %s" % '; '.join(desc.key_features))
        print("  Description: %s" % desc.description[:120])

    # ===== GENERATE: create new structures =====
    print("\n" + "=" * 60)
    print("GENERATE: Creating structures")
    print("=" * 60)

    # Crystal
    print("\n--- Crystal: Diamond Si ---")
    result = generate(CrystalSpec(composition='Si'))
    print("  %d atoms, a=%.3f A" % (len(result['structure']),
                                      result['structure'].lattice.a))

    # Amorphous from library
    print("\n--- Amorphous: SiO2 from library ---")
    try:
        result = generate(AmorphousSpec(composition='SiO2'))
        print("  %d atoms" % len(result['structure']))
    except Exception as e:
        print("  Error: %s" % e)

    # Heterojunction
    print("\n--- Heterojunction: Si / a-SiO2 ---")
    try:
        result = generate(HeterojunctionSpec(
            materials=[
                CrystalSpec(composition='Si'),
                AmorphousSpec(composition='SiO2'),
            ],
            interfaces=[{'miller_index': (1, 1, 1)}],
            gap=2.0,
            vacuum=15.0,
        ))
        print("  %d atoms" % len(result['structure']))
        print("  Info: %s" % result['info'])
    except Exception as e:
        print("  Error: %s" % e)

    # Nanoparticle
    print("\n--- Nanoparticle: Si sphere ---")
    try:
        result = generate(NanostructureSpec(
            core=CrystalSpec(composition='Si'),
            shape='sphere',
            dimensions={'radius': 8.0},
        ))
        print("  %d atoms" % len(result['structure']))
        print("  Info: %s" % result['info'])
    except Exception as e:
        print("  Error: %s" % e)

    # ===== ROUND-TRIP: generate then understand =====
    print("\n" + "=" * 60)
    print("ROUND-TRIP: Generate then understand")
    print("=" * 60)

    print("\n--- Generate TiN crystal, then analyze ---")
    result = generate(CrystalSpec(composition='TiN'))
    desc = understand(result['structure'], name='generated-TiN')
    print("  Classification: %s" % desc.classification)
    print("  Type: %s" % desc.structure_type)
    print("  Bonding: %s" % desc.bonding_type)
    print("  Description: %s" % desc.description[:120])
