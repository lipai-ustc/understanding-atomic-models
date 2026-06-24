---
name: Atomic Structure Project v2
description: Current state of the atomic structure project - parsing, segmentation, region extraction, 2D generation, web interface
type: project
---

**Project: understanding-atomic-models**

Core capabilities now complete (June 2026):

1. **Structure Parsing**: CIF/POSCAR/VASP file upload via web interface
2. **Automatic Segmentation**: Splits structures by composition (Si/SiO2 → 2 regions)
3. **Region Extraction**: Each region keeps same lattice box, can be viewed/downloaded separately
4. **2D Material Generation**: graphene, h-BN, MoS2, WS2, MoSe2, phosphorene
5. **Heterojunctions**: Crystal+crystal, crystal+amorphous, crystal+2D (graphene@Pt)
6. **Web Interface**: Two pages - "解析结构" (analyze) and "生成结构" (generate)

**Key architectural decisions:**
- Region extraction preserves original lattice so all regions can be compared/overlaid
- 2D materials use manual structure building (not pymatgen from_spacegroup) due to vacuum needs
- Natural language parser uses rule-based matching with LLM fallback
- NGL Viewer handles 3D visualization with per-region coloring

**What works:**
- Upload Si/SiO2 heterojunction → auto-segments into Si and SiO2 regions
- Generate "graphene@Pt" → creates graphene layer + Pt slab heterojunction
- Download individual regions as CIF files (same box, only that region's atoms)
- Toggle region visibility, view single region, or view full structure

**Project structure:**
- `src/` - Python modules (structure_generator.py, region_extractor.py, nl_parser.py, etc.)
- `web.py` - Flask web server
- `static/js/` - Frontend JavaScript (analyze.js, generate.js, viewer.js)
- `templates/base.html` - Main HTML layout
- `CIF/` - Example CIF files
- `Heterojunctions/` - Example heterojunction structures
