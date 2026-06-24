# Atomic Structure Analysis Pipeline - Report

## Overview

This pipeline takes CIF files containing atomic structures and produces
semantic descriptions that capture the essential physics:

- **Is it crystalline or amorphous?** (via space group symmetry)
- **What crystal structure type?** (diamond-cubic, fcc, rock-salt, etc.)
- **What local bonding environment?** (coordination, tetrahedral order)
- **What bonding type?** (covalent, metallic, ionic)

The key insight is analogous to image understanding with CNNs:
- **Local descriptors** (coordination, bond angles, order parameters) = "pixels"
- **Global metrics** (RDF, crystallinity) = "image-level features"
- **Periodicity detection** (spglib symmetry) = "scene classification"
- **Semantic description** = "caption generation"

## Architecture

```
CIF file → structure_loader.py → pymatgen Structure
    ↓
local_descriptors.py → per-atom: CN, bond angles, q_tet, q_oct
    ↓
global_metrics.py → RDF, g(r), crystallinity index
    ↓
periodicity_detector.py → spglib space group, periodicity per direction
    ↓
structure_classifier.py → semantic description
```

## Key Results

### Crystal vs Amorphous (100% correct)
- All 4 amorphous structures: space group P1, classified as "amorphous"
- All 29 crystal structures: real space group, classified as "bulk_crystal"

### Structure Type Identification
| Structure | Space Group | Identified Type |
|-----------|------------|----------------|
| diamond-Si | Fd-3m (#227) | diamond-cubic |
| fcc-Cu | Fm-3m (#225) | fcc |
| bcc-W | Im-3m (#229) | bcc |
| hcp-Co | P6₃/mmc (#194) | hcp |
| zincblende-GaAs | F-43m (#216) | zincblende |
| rock-salt-TiN | Fm-3m (#225) | rock-salt |
| wurtzite-GaN | P6₃mc (#186) | wurtzite |
| monoclinic-HfO₂ | P2₁/c (#14) | baddeleyite |
| cubic-HfO₂ | Fm-3m (#225) | fluorite |
| α-Al₂O₃ | R-3c (#167) | corundum |
| α-SiO₂ | P3₂21 (#154) | alpha-quartz |
| β-cristobalite | Fd-3m (#227) | beta-cristobalite |

### Amorphous Short-Range Order
| Structure | Key Feature |
|-----------|-------------|
| amorphous-Si | CN≈4 (84% 4-fold), q_tet=0.94 — retains tetrahedral SRO |
| amorphous-SiO₂ | Si CN=4, O CN=2 — perfect local connectivity |
| amorphous-HfO₂ | Hf CN≈6, O CN≈3 — disordered but retains SRO |
| amorphous-Al₂O₃ | Al CN≈4.5, O CN=3 — mixed coordination |

### Bonding Type Classification
| Category | Structures | Method |
|----------|------------|--------|
| Metallic | fcc-Cu, bcc-W, hcp-Co | Single metal element + high CN |
| Covalent | diamond-Si, diamond-Ge, zincblende-GaAs | Low CN + high q_tet |
| Ionic | rock-salt-TiN, fluorite-HfO₂ | Metal + anion (O, N) |
| Polar covalent | α-Al₂O₃ | Anion present + low CN + tetrahedral |

## Technical Decisions

1. **Adaptive cutoff**: 1.15 × first RDF peak position captures only
   first-shell neighbors. Fixed cutoffs fail for multi-element systems
   where different pairs have different bond lengths.

2. **Crystallinity detection**: spglib space group is the gold standard.
   sg = P1 at all tolerances → amorphous. sg > 1 at tolerance < 0.1 →
   crystalline. RDF-based methods are supplementary.

3. **Order parameters**: q_tet (tetrahedral) and q_oct (octahedral)
   measure how close each atom's coordination is to ideal geometry.
   These are the "CNN feature maps" that capture local structure.

## Remaining Challenges

1. **Mixed structures (heterojunctions)**: We don't have test cases for
   structures that combine crystalline + amorphous regions. The periodicity
   per-direction analysis should handle surfaces/slabs, but this needs
   testing with actual heterojunction data.

2. **Partial coordination**: For some structures (monoclinic-HfO₂),
   Hf has CN=7 (a mixed coordination), and the cutoff-based approach
   doesn't cleanly separate Hf-O from Hf-Hf bonds. Element-specific
   partial RDF cutoffs would improve this.

3. **Small unit cells**: The RDF approach works best with large supercells.
   For very small unit cells (like fcc-Cu with 4 atoms), the RDF has
   discrete delta-function peaks, making peak width analysis unreliable.

4. **Bonding type for GaAs/SiC**: Currently classified as "covalent" for
   GaAs (correct for III-V) but SiC is borderline. More sophisticated
   electronegativity-based classification would help.

## Next Steps (towards GNN-based understanding)

1. **Graph construction**: Build atom graphs from CIF structures with
   PBC-aware edges. This is the representation step — our current
   cutoff-based neighbor finding already provides the edge list.

2. **Node features**: Our local descriptors (CN, q_tet, q_oct) are
   exactly the node features a GNN would compute through message passing.
   The GNN advantage: it can learn *which* features matter, rather than
   us hand-coding them.

3. **Training data**: Our 33 structures are enough for a proof-of-concept
   pipeline but not for training a GNN. We'd need thousands of labeled
   structures (from Materials Project, OQMD, etc.).

4. **The generation direction**: Once we can understand structures,
   generating them from natural language is the inverse problem.
   This requires: text → structural constraints → graph → 3D coordinates.
