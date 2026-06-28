# Understanding Atomic Models

*lipai@mail.sim.ac.cn*

A pipeline for **understanding** and **generating** atomic structures, with a Crystal Toolkit web interface supporting Chinese/English bilingual switching.

The key analogy: CNN understands images by local features → mid-level patterns → global semantics. We do the same for atomic structures: local descriptors → region analysis → semantic description.

![Screenshot](static/snapshot.png)

## Quick Start

### Web Interface

```bash
pip install -r requirements.txt
python web_ct.py
# Open http://localhost:8050
```

Click **中文/EN** to toggle language. Upload a CIF file to analyze, or type a natural language description to generate structures.

### Python API

```python
from src.api import understand, generate, CrystalSpec, AmorphousSpec

# Understand an existing structure
from src.structure_loader import load_single_cif
sd = load_single_cif("CIF/CIF/diamond-Si.cif")
desc = understand(sd)
print(desc.classification)   # "bulk_crystal"
print(desc.structure_type)   # "diamond-cubic Si"
print(desc.bonding_type)     # "covalent"

# Generate a crystal structure
result = generate(CrystalSpec(composition="TiN"))
structure = result['structure']

# Retrieve amorphous structure from library
result = generate(AmorphousSpec(composition="SiO2"))
```

## Web Features

### Analyze Tab
- Upload CIF/POSCAR/VASP files and view in 3D (ball+stick / spacefill / wireframe)
- Automatic classification: bulk crystal, amorphous, surface/slab, composite
- Space group, crystal system, bonding type, shape detection
- **Region splitting**: heterogeneous structures are automatically segmented into composition-based regions, with a middle panel showing:
  - **Full structure** — all atoms, same box
  - **Region split** — each region with composition, shape, coordination stats
  - **Region combinations** — pairs of adjacent regions (e.g. TiN+HfO2)
- Click any region card to view that region alone in 3D
- Download individual regions or full structure as CIF

### Generate Tab

Two generation modes:

**JSON mode** (recommended for complex structures):
1. Click 📥 Download Prompt for JSON on the Generate tab to download 
2. Paste the file content to any free LLM (ChatGPT, Qwen, DeepSeek, etc.) along with your structure description
3. The LLM outputs a complete JSON spec following the built-in schema
4. Paste the JSON back into the input box and click Generate

The prompt file includes:
- Complete field reference with defaults
- 7 annotated examples (single crystal, amorphous, heterojunctions, multi-layer, with thickness/units)
- Material database (40+ crystals, 6 amorphous)
- Unit conversion rules (nm→Å)
- Parsing guide for Chinese and English input

**Natural language mode** (for quick single-composition requests):
- `Si`, `SiO2`, `Si/SiO2 heterojunction`, `Si nanoparticle radius 8`, `BaTiO3 3x3x3 supercell`

Both modes automatically analyze and segment the generated structure.

## Understanding Pipeline

| Module | What it does |
|--------|-------------|
| `structure_loader.py` | Load CIF/XSD files into pymatgen Structure |
| `local_descriptors.py` | Per-atom: coordination number, q_tet, q_oct, bond angles |
| `global_metrics.py` | RDF, crystallinity index, density profiles |
| `periodicity_detector.py` | spglib symmetry + periodicity per direction |
| `structure_classifier.py` | Combine all into semantic descriptions (zh/en bilingual) |
| `mineral_names.py` | ~90 entries: (composition, sg#) → mineral name |
| `shape_recognizer.py` | PCA-based shape: sphere, cylinder, shell, slab |
| `structure_segmenter.py` | Bond-graph connected components + chemical fingerprint clustering; spatial gap detection for heterojunctions |
| `heterojunction_analyzer.py` | Density-based region detection |
| `region_extractor.py` | Extract individual regions as separate CIF structures keeping the same lattice box |
| `nl_parser.py` | Parse natural language into structured generation specifications |

## Generation Pipeline

Generation decouples "understand user intent" (LLM via JSON) from "build atoms" (Python assembly engine).

Workflow: `PROMPT_FOR_JSON.md` → any LLM → JSON spec → `assembly_engine.py` → 3D structure

| Module | What it does |
|--------|-------------|
| `nl_parser.py` | Rule-based natural language parser (quick single-composition requests) |
| `json_spec_parser.py` | Parse and validate JSON generation specs (3D spatial + old z-stack), fill defaults |
| `assembly_engine.py` | Assemble 3D structure: shape clipping, relative placement, conflict resolution |
| `fullerene_builder.py` | buckygen + spectral embedding → perfect sp² fullerenes and CNT caps |
| `structure_library.py` | Index 10,000+ CIF structures (Zenodo amorphous + Barnes fullerenes + MS-Structures) |
| `structure_generator.py` | Generate crystals (15 prototypes), amorphous (library), heterojunctions, nanostructures |
| `api.py` | Unified API: `understand(lang='zh'/'en')` and `generate()` |

### JSON Spec Format (3D Spatial Partitioning)

The new format uses shape-based regions in a 3D box. Old z-stack format (`thickness`/`gap_above`) is auto-converted.

```json
{
  "name": "string",
  "box": { "size": [Lx, Ly, Lz], "delete_conflicts": bool, "conflict_cutoff": 0.6, "conflict_preference": "amorphous" },
  "regions": [
    {
      "id": "string",
      "shape": { "type": "slab|cylinder|sphere|shell|tube|cap", ... },
      "material": { "type": "crystal|amorphous|sp2_carbon", "composition": "formula", ... },
      "placement": { "relative_to": "region_id", "on_surface": true, "offset": [0, 0, 0] }
    }
  ]
}
```

Each region = a 3D shape filled with material. Regions partition the box volume; unfilled space is vacuum.
`placement` (optional) positions a region relative to another region's surface — e.g. CNT on top of a Pt cluster.

### Supported Shapes

| Shape | Description |
|-------|-------------|
| `slab` | Planar layer, fills xy within z_range |
| `cylinder` | Solid axial rod |
| `sphere` | Solid sphere / nanoparticle |
| `shell` | Hollow concentric annulus (cylinder or sphere base) |
| `tube` | Hollow cylindrical shell (interior vacuum, for CNTs) |
| `cap` | Hemisphere cap (matches CNT chirality for seamless junctions) |

### Supported Materials

| Type | Description |
|------|-------------|
| `crystal` | 15 prototypes (fcc, bcc, hcp, diamond, rock_salt, zincblende, wurtzite, etc.) |
| `amorphous` | 10,000+ structures from Zenodo + built-in library |
| `sp2_carbon` | CNT (`form: nanotube`, chirality [n,m]) or fullerene cap (`form: fullerene_cap`) |

### Nanostructure Examples

**CNT on Pt cluster** (tube + relative placement):
```json
{"name":"Pt_CNT","box":{"size":[40,40,80]},"regions":[
  {"id":"pt","shape":{"type":"sphere","center":[20,20,20],"radius":10},"material":{"type":"amorphous","composition":"Pt"}},
  {"id":"cnt","shape":{"type":"tube","axis":"z","radius":8,"z_range":[32,62],"wall_thickness":2.0},"material":{"type":"sp2_carbon","composition":"C","form":"nanotube","chirality":[12,12]},"placement":{"relative_to":"pt","on_surface":true,"offset":[0,0,2.0]}}
]}
```

**GAA nanowire** (cylinder + shells): see `PROMPT_FOR_JSON.md` for the full prompt with 13 examples.

## Internationalization

- Full Chinese/English bilingual support in the web interface
- Click the language button in the top bar to toggle at any time
- Static labels update instantly; analysis results re-render in the new language
- Python API: `understand(structure, lang='zh')` or `understand(structure, lang='en')`

## Validation Results

- Crystal classification: **5/5** correct (diamond-Si, fcc-Cu, rock-salt TiN, zincblende GaAs, monoclinic HfO2)
- Amorphous classification: **3/3** correct
- Bonding type: all correct (covalent, metallic, polar_covalent, ionic)
- Round-trip (generate → understand): Si, TiN, BaTiO3 all correctly re-identified

## Requirements

```
pymatgen>=2024.1
spglib>=2.0
numpy>=1.24
scipy>=1.10
dash>=2.14
dash-bootstrap-components>=1.5
crystal-toolkit>=2024
```

## Project Structure

```
src/                     - Python source code (25+ modules)
templates/               - HTML template (NGL Viewer version)
static/                  - JS/CSS (i18n module, NGL viewer, PROMPT_FOR_JSON.md download)
PROMPT_FOR_JSON.md       - Self-contained prompt for LLM-driven JSON generation (13 examples)
CIF/CIF/                 - 33 curated test structures
MS-Structures/           - 200+ structures from Materials Studio
MS-Structures/Amorphous-Zenodo/  - 10,000 multi-component amorphous oxides
MS-Structures/Fullerenes/        - 7,461 fullerene CIFs (C20-C720)
melt-quench/             - Amorphous generation via Allegro ML potential MD
Heterojunctions/         - Built test heterojunctions
Generated/               - Output directory (gitignored)
web_ct.py                - Dash Crystal Toolkit web app (main entry)
verify.py                - One-click syntax/truncation check for all Python files
test_generation.py       - End-to-end test: JSON → assembly → verify (16 test cases)
test_cases.json          - Test case definitions
fullerene_from_buckygen.py  - Standalone fullerene builder (buckygen + spectral embedding)
```
