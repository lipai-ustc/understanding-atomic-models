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
- Natural language input: `Si`, `SiO2`, `Si/SiO2 heterojunction`, `Si nanoparticle radius 8`, `BaTiO3 3x3x3 supercell`
- Preview parse to see how your input is interpreted
- Generated structure is automatically analyzed and segmented
- 15+ crystal prototypes, amorphous library (300+ structures), heterojunctions, nanostructures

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

| Module | What it does |
|--------|-------------|
| `structure_library.py` | Index 300+ CIF structures, query by composition/type/keyword |
| `structure_generator.py` | Generate crystals (15 prototypes), amorphous (library), heterojunctions, nanostructures |
| `api.py` | Unified API: `understand(lang='zh'/'en')` and `generate()` |

### Supported Crystal Prototypes

fcc, bcc, hcp, diamond, graphite, rock_salt, zincblende, wurtzite, fluorite, cesium_chloride, perovskite, corundum, rutile, spinel, baddeleyite

### Nanostructure Shapes

Sphere (nanoparticle), cylinder (nanowire), slab (thin film), with optional concentric shells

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
src/              - Python source code (16 modules)
templates/        - HTML template (NGL Viewer version)
static/           - JS/CSS (i18n module, NGL viewer, Crystal viewer)
CIF/CIF/          - 33 curated test structures
MS-Structures/    - 200+ structures from Materials Studio
Heterojunctions/  - Built test heterojunctions
web_ct.py         - Dash Crystal Toolkit web app (main entry)
```
