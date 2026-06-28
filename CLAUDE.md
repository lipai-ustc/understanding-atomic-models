# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Commands

```bash
# Install (venv recommended)
pip install -r requirements.txt

# Run the web app (Dash/Crystal Toolkit on port 8050)
python web_ct.py

# Verify all Python files for syntax errors / null corruption
python verify.py

# Run the JSON-spec generation test suite (12 end-to-end cases)
python test_generation.py

# Quick smoke tests for the pipeline and web internals
python test_pipeline.py
python test_web_internal.py
python test_parser.py

# Build a fullerene from buckygen (C60, C180, C240, etc.)
python fullerene_from_buckygen.py <n_carbon_atoms>

# Run melt-quench MD for amorphous structures (cluster: 7x RTX 4090 + 1x A100)
python melt-quench/run_melt_quench.py --help
```

buckygen must be compiled at `/tmp/buckygen-1.1/buckygen-1.1/buckygen`. Compile with:
```bash
cd /tmp/buckygen-1.1/buckygen-1.1 && make CC="gcc -std=gnu89"
```

## Architecture

This is a pipeline for **understanding** (CIF → segmentation → classification → semantic description) and **generating** (JSON spec → assembly → pymatgen Structure) atomic structures. The core analogy: local descriptors → region analysis → semantic description, like CNNs for images.

### Two main pipelines

**Understand:** `structure_loader.py` → `local_descriptors.py` / `global_metrics.py` / `periodicity_detector.py` → `structure_classifier.py` → `structure_segmenter.py` → `shape_recognizer.py` → `api.understand()`

**Generate (JSON path — primary):** `PROMPT_FOR_JSON.md` (LLM prompt) → any LLM → JSON → `json_spec_parser.py` → `assembly_engine.py` → pymatgen Structure

**Generate (NL path — simple requests):** natural language → `nl_parser.py` (rule-based) → `structure_generator.py` → Structure

**Generate (fullerene path):** `buckygen` (graph topology) → `fullerene_from_buckygen.py` (spectral sphere embedding + force-directed refinement) → CIF

### JSON spec: two formats, transparent backward-compat

The JSON spec now supports two formats, auto-detected by `json_spec_parser.py`:

**NEW (3D spatial partitioning):** regions are 3D shapes (slab/cylinder/sphere/shell) that partition the total `box.size`. Each region has a `shape` (geometry) + `material` (crystal/amorphous). Supports GAA nanowires, nanoparticles, core-shell structures.

**OLD (z-stacking):** planar slabs with `thickness`/`gap_above` inside `box.xy`/`box.vacuum`. Auto-converted to the new format internally via `_convert_old_spec_to_3d()`.

Key new dataclasses in `json_spec_parser.py`: `ShapeSpec`, `MaterialSpec`, `RegionSpec3D`, `BoxSpec3D`, `StructureSpec3D`.

`assembly_engine.py` dispatches old → `_assemble()` and new → `_assemble_3d()`. New assembly: generate bulk material → orient → clip to shape → combine → resolve conflicts → orthorhombic cell.

### Fullerene pipeline (cap+CNT building)

`fullerene_from_buckygen.py` is the end-to-end pipeline:
1. `buckygen` → triangulation graph (correct sp² topology by construction)
2. `build_dual()` → carbon graph (degree-3 cubic graph)
3. `spectral_embedding()` → normalized Laplacian eigenvectors → initial sphere embedding
4. `refine_carbon()` → force-directed refinement with bond springs (1.42Å) + dist-2 scaffolding (2.46Å) + repulsion

Works perfectly for icosahedral fullerenes: N = 20(h²+hk+k²) — C60, C80, C140, C180, C240, C260, C320, etc. Non-icosahedral sizes have poor spectral embedding.

### Melt-quench amorphous workflow

`melt-quench/` directory for generating amorphous structures via MD:
- `generate_initial_structures.py` — 34 POSCAR compositions across 4 tiers (T1 semiconductor, T2 dielectrics, T3 metals, T4 glasses)
- `run_melt_quench.py` — Allegro ML potential (nequip) melt-quench protocol: heat → NPT melt → NPT quench → relax. GPU auto-detection, multi-GPU support
- `submit_all.sh`, `run_parallel.sh` — cluster job submission
- `build_cnt_cap.py` — CNT + fullerene cap junction builder

### Entry points

- `api.py` — Unified API: `understand(structure, lang='zh'/'en')` and `generate(spec)`. Uses `StructureDescription` and `RegionDescription` dataclasses.
- `web_ct.py` — Dash app (not Flask, despite `web_ct_part1.py` and `web_ct_fixed.py` being earlier versions). Main web entry at port 8050. Imports from `src/` via `sys.path` insertion.
- `assembly_engine.py` — JSON-driven assembly: `_assemble_3d()` for 3D spatial specs, `_assemble()` dispatches to it after old→new conversion.

### Structure library and prototypes

`structure_library.py` indexes CIF files from `CIF/CIF/`, `MS-Structures/`, `Heterojunctions/`, and `MS-Structures/Amorphous-Zenodo/` (10,000 multi-component amorphous oxides from Zenodo). `structure_generator.py` has 15 hardcoded crystal `PROTOTYPES` (fcc, bcc, hcp, diamond, graphite, rock_salt, zincblende, wurtzite, fluorite, cesium_chloride, perovskite, corundum, rutile, spinel, baddeleyite) via `pymatgen.Structure.from_spacegroup()`.

### Segmentation

`structure_segmenter.py` uses a PBC-aware bond graph (covalent radii) → Union-Find connected components → chemical fingerprint clustering → region merging. Does NOT reposition atoms — regions are index groups within the same lattice.

### Internationalization

The web UI supports Chinese/English toggle. `web_ct.py` has a `T` dict with `'zh'`/`'en'` keys for all UI text. `structure_classifier.py` returns bilingual descriptions via the `lang` parameter.

### Key data directories

- `CIF/CIF/` — 33 curated test structures
- `MS-Structures/` — 200+ structures from Materials Studio
- `MS-Structures/Amorphous-Zenodo/` — 10,000 amorphous CIFs (B-Co-Fe-Mo-Ni-O)
- `MS-Structures/Fullerenes/` — 7,461 fullerene CIFs (C20-C720, Barnes dataset)
- `Heterojunctions/` — built test heterojunctions (gitignored when generated)
- `Generated/` — gitignored output directory
- `melt-quench/structures/` — 34 composition tiers for melt-quench initialization
