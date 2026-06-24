"""
nl_parser.py - Natural Language parser for structure generation requests.

Parses user's natural language input into structured generation specifications.

Strategy:
1. Rule-based matching first (no external dependencies)
2. LLM API fallback if rules fail (optional, needs API key)

Supported patterns:
  - "Si" / "生成Si晶体" → CrystalSpec(composition='Si')
  - "SiO2" / "生成SiO2非晶" → AmorphousSpec(composition='SiO2')
  - "Si/SiO2异质结" / "Si / amorphous-SiO2" → HeterojunctionSpec
  - "Si纳米颗粒" / "nanoparticle Si" → NanostructureSpec(shape='sphere')
  - "Si纳米线" / "nanowire Si" → NanostructureSpec(shape='cylinder')
  - "Si薄膜" / "Si thin film" → NanostructureSpec(shape='slab')
  - "graphene@Pt" / "Pt上的graphene" → HeterojunctionSpec
  - "graphene" / "石墨烯" / "MoS2" → SheetSpec (2D material)
"""

import re
import os
from dataclasses import dataclass, field
from typing import Optional, List


# ===== Output data classes =====

@dataclass
class ParsedRequest:
    """Result of parsing a natural language request."""
    spec_type: str  # 'crystal', 'amorphous', 'heterojunction', 'nanostructure', 'sheet'
    specs: list = field(default_factory=list)  # list of spec dicts
    description: str = ''  # human-readable description of what was parsed
    confidence: float = 0.0  # 0.0-1.0
    method: str = 'rule'  # 'rule' or 'llm'


# ===== Chemical formula extraction =====

# Pattern for chemical formulas (e.g., Si, SiO2, BaTiO3, Al2O3)
# Matches element symbol (uppercase + optional lowercase) followed by optional count.
#
# IMPORTANT: \b word boundary fails with Chinese text (e.g. "SiO2异质结")
# because Chinese chars are not \w. Instead, match formulas starting with an
# uppercase letter and ending before a non-[A-Za-z0-9] character or EOS.
FORMULA_PATTERN = re.compile(
    r'([A-Z][a-z]?(?:\d+(?:\.\d+)?)?(?:[A-Z][a-z]?(?:\d+(?:\.\d+)?)?)*?)'
    r'(?=[^A-Za-z0-9]|$)'
)

# Single-letter element symbols (valid 1-char formulas)
_VALID_ELEMENTS_1 = {'H', 'B', 'C', 'N', 'O', 'F', 'P', 'S', 'K', 'V', 'W', 'Y', 'I', 'U'}

# Special keywords that map to specific compositions
KEYWORD_TO_FORMULA = {
    'graphene': 'C',
    '石墨烯': 'C',
    'graphite': 'C',
    '石墨': 'C',
    'diamond': 'C',
    '金刚石': 'C',
}

# Known compositions
KNOWN_CRYSTALS = {
    'Si', 'Ge', 'C', 'Cu', 'Au', 'Ag', 'Al', 'Ni', 'Pt', 'Pd',
    'W', 'Fe', 'Cr', 'Mo', 'Co', 'Ti',
    'NaCl', 'TiN', 'TaN', 'MgO', 'CaO',
    'GaAs', 'GaP', 'InP', 'SiC', 'ZnS',
    'GaN', 'AlN', 'ZnO', 'InN',
    'CaF2', 'HfO2', 'ZrO2', 'CeO2',
    'BaTiO3', 'SrTiO3',
    'Al2O3', 'Fe2O3', 'TiO2', 'SnO2',
    'MgAl2O4',
    'BN', 'Si3N4', 'CoSi2', 'SiNi', 'WN',
}

KNOWN_AMORPHOUS = {
    'SiO2', 'Si', 'Al2O3', 'HfO2', 'Si3N4', 'GeO2',
    'Na2Si2O5', 'Rb2Si2O5',
}

# Known 2D materials
KNOWN_2D_MATERIALS = {
    'graphene': 'C',
    '石墨烯': 'C',
    'h-BN': 'BN',
    'hBN': 'BN',
    'MoS2': 'MoS2',
    'WS2': 'WS2',
    'MoSe2': 'MoSe2',
    'phosphorene': 'P',
    '黑磷': 'P',
}

# Keywords for structure type detection
HETEROJUNCTION_KEYWORDS = {
    '异质结', 'heterojunction', 'junction', 'interface', '界面',
    '异质', 'hetero', 'superlattice', '超晶格',
}

NANOPARTICLE_KEYWORDS = {
    '纳米颗粒', 'nanoparticle', '纳米粒子', 'quantum dot', '量子点',
    'NP',
}

NANOWIRE_KEYWORDS = {
    '纳米线', 'nanowire', '纳米棒', 'nanorod', '纳米柱',
}

THIN_FILM_KEYWORDS = {
    '薄膜', 'thin film', 'thin-film', 'film', 'slab', '膜', 'sheet',
    '纳米片', 'nanosheet',
}

AMORPHOUS_KEYWORDS = {
    '非晶', 'amorphous', 'a-', 'glass', '玻璃', '无定形', '无序',
}

CRYSTAL_KEYWORDS = {
    '晶体', 'crystal', 'crystalline', '单晶', 'bulk',
}

GRAPHENE_KEYWORDS = {
    'graphene', '石墨烯', 'graphite', '石墨',
}

SHEET_2D_KEYWORDS = {
    '2D', '2d', 'monolayer', '单层', 'sheet',
    'graphene', '石墨烯', 'h-BN', 'hBN', 'MoS2', 'WS2', 'MoSe2',
    'phosphorene', '黑磷',
}


def extract_formulas(text):
    """
    Extract chemical formulas from text.

    Returns list of (formula, start, end) tuples.
    Handles both chemical formulas (Si, SiO2, BaTiO3) and special
    keywords (graphene -> C).
    """
    results = []

    # First, find special keywords (graphene, graphite, etc.) and replace
    # them with their formula equivalents for position tracking
    text_lower = text.lower()
    keyword_spans = []  # (start, end, formula) for keywords
    for kw, formula in KEYWORD_TO_FORMULA.items():
        for m in re.finditer(re.escape(kw), text_lower):
            keyword_spans.append((m.start(), m.end(), formula))

    # Find chemical formulas via regex
    for m in FORMULA_PATTERN.finditer(text):
        formula = m.group(1).strip()
        if not formula or len(formula) < 1:
            continue
        # Filter out single-letter matches that are not real elements
        # (e.g., the "A" in "amorphous" or "S" in "SiO2")
        # Single-element formulas must be valid element symbols
        if len(formula) == 1:
            if formula not in _VALID_ELEMENTS_1:
                continue
        # Two-char formulas: first char uppercase, second lowercase (element)
        # or uppercase+digit. Validate it looks like a real formula.
        results.append((formula, m.start(), m.end()))

    # Merge keyword matches (avoid duplicates with regex matches)
    existing_spans = set((s, e) for s, e, _ in results)
    for s, e, formula in keyword_spans:
        if (s, e) not in existing_spans:
            results.append((formula, s, e))

    # Sort by position
    results.sort(key=lambda x: x[1])
    return results


def classify_formula(formula):
    """
    Classify a formula as crystal, amorphous, or unknown.

    Priority: crystal wins if the formula exists in both lists, since most
    materials have a well-defined crystalline form. Only return 'amorphous'
    if the formula is amorphous-only (not in the crystal list).
    """
    if formula in KNOWN_CRYSTALS:
        return 'crystal'
    if formula in KNOWN_AMORPHOUS:
        return 'amorphous'
    return 'unknown'


def detect_structure_type(text):
    """Detect the type of structure from keywords in text."""
    text_lower = text.lower()

    for kw in HETEROJUNCTION_KEYWORDS:
        if kw.lower() in text_lower:
            return 'heterojunction'

    for kw in NANOPARTICLE_KEYWORDS:
        if kw.lower() in text_lower:
            return 'nanoparticle'

    for kw in NANOWIRE_KEYWORDS:
        if kw.lower() in text_lower:
            return 'nanowire'

    for kw in THIN_FILM_KEYWORDS:
        if kw.lower() in text_lower:
            return 'slab'

    for kw in AMORPHOUS_KEYWORDS:
        if kw.lower() in text_lower:
            return 'amorphous'

    for kw in CRYSTAL_KEYWORDS:
        if kw.lower() in text_lower:
            return 'crystal'

    return None


def detect_graphene(text):
    """Check if text mentions graphene/graphite."""
    text_lower = text.lower()
    for kw in GRAPHENE_KEYWORDS:
        if kw.lower() in text_lower:
            return True
    return False


def detect_2d_material(text):
    """
    Check if text mentions a 2D material (graphene, h-BN, MoS2, etc.).

    Returns the material name if found, None otherwise.
    """
    text_lower = text.lower()

    # Check for known 2D material names first
    for name, formula in KNOWN_2D_MATERIALS.items():
        if name.lower() in text_lower:
            return name

    # Check for explicit 2D keywords + composition
    has_2d_keyword = any(kw.lower() in text_lower for kw in SHEET_2D_KEYWORDS)
    if has_2d_keyword:
        formulas = extract_formulas(text)
        if formulas:
            return formulas[0][0]  # Return the first formula found

    return None


def parse_heterojunction(text, formulas):
    """
    Parse a heterojunction request.

    Supports:
      - "Si/SiO2异质结"
      - "Si / amorphous-SiO2"
      - "graphene@Pt"
      - "TiN(100)/HfO2"
    """
    materials = []

    # Check for separator patterns: / or @
    separators = re.split(r'[/@]', text)
    if len(separators) >= 2:
        for sep in separators:
            sep = sep.strip()
            # Try to extract formula from each part
            extracted = extract_formulas(sep)
            if extracted:
                formula = extracted[0][0]
            else:
                # Try to match known keywords like "graphene", "graphite"
                if detect_graphene(sep):
                    formula = 'C'
                else:
                    continue

            # Check if this is a 2D material
            mat_2d = detect_2d_material(sep)

            if mat_2d:
                # This is a 2D material (graphene, h-BN, MoS2, etc.)
                materials.append({
                    'type': 'sheet',
                    'spec': {
                        'composition': KNOWN_2D_MATERIALS.get(mat_2d, formula),
                        'prototype': mat_2d,
                    },
                })
            else:
                # Determine if amorphous
                sep_lower = sep.lower()
                has_amorph_kw = any(kw.lower() in sep_lower for kw in AMORPHOUS_KEYWORDS)
                has_crystal_kw = any(kw.lower() in sep_lower for kw in CRYSTAL_KEYWORDS)

                is_amorphous = has_amorph_kw
                if not is_amorphous and not has_crystal_kw:
                    if classify_formula(formula) == 'amorphous':
                        is_amorphous = True

                # Extract miller index if present, e.g., (100), (111)
                miller_match = re.search(r'\((\d+)\s*,?\s*(\d+)\s*,?\s*(\d+)\)', sep)
                miller = None
                if miller_match:
                    miller = (int(miller_match.group(1)),
                              int(miller_match.group(2)),
                              int(miller_match.group(3)))

                if is_amorphous:
                    materials.append({
                        'type': 'amorphous',
                        'spec': {'composition': formula, 'source': 'library'}
                    })
                else:
                    spec = {'composition': formula}
                    if miller:
                        spec['miller_index'] = list(miller)
                    materials.append({
                        'type': 'crystal',
                        'spec': spec,
                    })

    if len(materials) >= 2:
        spec = {
            'type': 'heterojunction',
            'materials': materials,
        }
        mat_names = []
        for m in materials:
            prefix = 'a-' if m['type'] == 'amorphous' else ''
            mat_names.append('%s%s' % (prefix, m['spec']['composition']))
        desc = 'Heterojunction: %s' % ' / '.join(mat_names)

        return ParsedRequest(
            spec_type='heterojunction',
            specs=[spec],
            description=desc,
            confidence=0.85,
            method='rule',
        )

    return None


def parse_nanostructure(text, formulas, shape):
    """Parse a nanostructure request (nanoparticle, nanowire, slab)."""
    if not formulas:
        return None

    formula = formulas[0][0]

    spec = {
        'type': 'nanostructure',
        'shape': shape,
        'core': {
            'composition': formula,
        },
        'dimensions': {},
    }

    # Extract dimensions if present
    if shape == 'sphere':
        radius_match = re.search(r'半径\s*(\d+(?:\.\d+)?)\s*(?:Å|A|angstrom)?', text)
        radius_match2 = re.search(r'radius\s*(\d+(?:\.\d+)?)', text, re.IGNORECASE)
        if radius_match:
            spec['dimensions']['radius'] = float(radius_match.group(1))
        elif radius_match2:
            spec['dimensions']['radius'] = float(radius_match2.group(1))
        else:
            spec['dimensions']['radius'] = 8.0
    elif shape == 'cylinder':
        radius_match = re.search(r'半径\s*(\d+(?:\.\d+)?)', text)
        height_match = re.search(r'高度\s*(\d+(?:\.\d+)?)', text)
        height_match2 = re.search(r'height\s*(\d+(?:\.\d+)?)', text, re.IGNORECASE)
        if radius_match:
            spec['dimensions']['radius'] = float(radius_match.group(1))
        else:
            spec['dimensions']['radius'] = 5.0
        if height_match:
            spec['dimensions']['height'] = float(height_match.group(1))
        elif height_match2:
            spec['dimensions']['height'] = float(height_match2.group(1))
        else:
            spec['dimensions']['height'] = 20.0
    elif shape == 'slab':
        thickness_match = re.search(r'厚度\s*(\d+(?:\.\d+)?)', text)
        thickness_match2 = re.search(r'thickness\s*(\d+(?:\.\d+)?)', text, re.IGNORECASE)
        if thickness_match:
            spec['dimensions']['thickness'] = float(thickness_match.group(1))
        elif thickness_match2:
            spec['dimensions']['thickness'] = float(thickness_match2.group(1))
        else:
            spec['dimensions']['thickness'] = 10.0

    shape_names = {'sphere': '纳米颗粒', 'cylinder': '纳米线', 'slab': '薄膜'}
    desc = '%s: %s' % (shape_names.get(shape, shape), formula)

    return ParsedRequest(
        spec_type='nanostructure',
        specs=[spec],
        description=desc,
        confidence=0.8,
        method='rule',
    )


def parse_sheet(text):
    """
    Parse a 2D sheet/monolayer material request.

    Handles: "graphene", "MoS2 monolayer", "h-BN", "石墨烯", etc.

    Returns ParsedRequest or None.
    """
    material_name = detect_2d_material(text)
    if material_name is None:
        return None

    # Map material name to composition
    composition = KNOWN_2D_MATERIALS.get(material_name, material_name)

    spec = {
        'type': 'sheet',
        'spec': {
            'composition': composition,
            'prototype': material_name,
        },
    }

    # Extract supercell if present, e.g., "3x3", "2x2x1"
    supercell_match = re.search(r'(\d+)\s*[x×X]\s*(\d+)(?:\s*[x×X]\s*(\d+))?', text)
    if supercell_match:
        sa = int(supercell_match.group(1))
        sb = int(supercell_match.group(2))
        sc = int(supercell_match.group(3)) if supercell_match.group(3) else 1
        spec['spec']['supercell'] = [sa, sb, sc]

    desc = '2D Sheet: %s' % material_name

    return ParsedRequest(
        spec_type='sheet',
        specs=[spec],
        description=desc,
        confidence=0.85,
        method='rule',
    )


def parse_single_composition(text, formulas):
    """Parse a simple single-composition request."""
    if not formulas:
        return None

    formula = formulas[0][0]
    type_hint = detect_structure_type(text)

    # Decide crystal vs amorphous:
    # - Explicit keyword hint wins
    # - Otherwise, auto-classify by known lists
    if type_hint == 'amorphous':
        use_amorphous = True
    elif type_hint == 'crystal':
        use_amorphous = False
    else:
        # No explicit hint: auto-detect
        cls = classify_formula(formula)
        use_amorphous = (cls == 'amorphous')

    if use_amorphous:
        spec = {
            'type': 'amorphous',
            'spec': {'composition': formula, 'source': 'library'},
        }
        return ParsedRequest(
            spec_type='amorphous',
            specs=[spec],
            description='Amorphous: %s' % formula,
            confidence=0.8,
            method='rule',
        )
    else:
        spec = {
            'type': 'crystal',
            'spec': {'composition': formula},
        }
        # Extract supercell if present, e.g., "3x3x3", "2x2x1"
        supercell_match = re.search(r'(\d+)\s*[x×X]\s*(\d+)\s*[x×X]\s*(\d+)', text)
        if supercell_match:
            spec['spec']['supercell'] = [
                int(supercell_match.group(1)),
                int(supercell_match.group(2)),
                int(supercell_match.group(3)),
            ]

        return ParsedRequest(
            spec_type='crystal',
            specs=[spec],
            description='Crystal: %s' % formula,
            confidence=0.9,
            method='rule',
        )


def parse_natural_language(text):
    """
    Main entry point: parse a natural language request into generation specs.

    Uses rule-based matching first. Returns ParsedRequest.

    Args:
        text: user's natural language input

    Returns:
        ParsedRequest object
    """
    if not text or not text.strip():
        return ParsedRequest(
            spec_type='unknown',
            specs=[],
            description='Empty input',
            confidence=0.0,
            method='rule',
        )

    text = text.strip()
    formulas = extract_formulas(text)
    structure_type = detect_structure_type(text)

    # 1. Check for 2D materials first (graphene, h-BN, MoS2, etc.)
    # If there's a separator (/ or @), the 2D material is part of a heterojunction
    if detect_2d_material(text):
        if '/' in text or '@' in text:
            result = parse_heterojunction(text, formulas)
            if result:
                return result
        else:
            result = parse_sheet(text)
            if result:
                return result

    # 2. Heterojunction (check separators first)
    if '/' in text or '@' in text or structure_type == 'heterojunction':
        result = parse_heterojunction(text, formulas)
        if result:
            return result

    # 3. Nanostructure
    if structure_type == 'nanoparticle':
        result = parse_nanostructure(text, formulas, 'sphere')
        if result:
            return result

    if structure_type == 'nanowire':
        result = parse_nanostructure(text, formulas, 'cylinder')
        if result:
            return result

    if structure_type == 'slab':
        result = parse_nanostructure(text, formulas, 'slab')
        if result:
            return result

    # 4. Explicit amorphous/crystal
    if structure_type in ('amorphous', 'crystal'):
        result = parse_single_composition(text, formulas)
        if result:
            return result

    # 5. Default: try as crystal
    if formulas:
        result = parse_single_composition(text, formulas)
        if result:
            return result

    # 6. Fallback to LLM
    result = parse_with_llm(text)
    if result:
        return result

    return ParsedRequest(
        spec_type='unknown',
        specs=[],
        description='Could not understand request: "%s"' % text,
        confidence=0.0,
        method='rule',
    )


def parse_with_llm(text):
    """
    Use LLM API to parse natural language into structure specs.

    Supports OpenAI-compatible APIs. Requires OPENAI_API_KEY and
    optionally OPENAI_API_BASE environment variables.

    Returns ParsedRequest or None if LLM is unavailable or fails.
    """
    api_key = os.environ.get('OPENAI_API_KEY')
    api_base = os.environ.get('OPENAI_API_BASE', 'https://api.openai.com/v1')

    if not api_key:
        return None

    try:
        import requests

        system_prompt = """You are a materials science assistant. Parse the user's request for generating an atomic structure into a JSON specification.

Respond with ONLY a JSON object (no markdown, no explanation) with these fields:
- "type": one of "crystal", "amorphous", "heterojunction", "nanostructure", "sheet"
- "spec": the specification object

For "crystal":
{"type": "crystal", "spec": {"composition": "Si", "supercell": [1,1,1]}}

For "amorphous":
{"type": "amorphous", "spec": {"composition": "SiO2"}}

For "heterojunction":
{"type": "heterojunction", "materials": [
  {"type": "crystal", "spec": {"composition": "Si"}},
  {"type": "amorphous", "spec": {"composition": "SiO2"}}
], "miller_index": [1,1,1]}

For "nanostructure":
{"type": "nanostructure", "shape": "sphere"|"cylinder"|"slab", "core": {"composition": "Si"}, "dimensions": {"radius": 8.0}}

For "sheet" (2D materials like graphene, h-BN, MoS2):
{"type": "sheet", "spec": {"composition": "C", "prototype": "graphene"}}

Available crystal prototypes: fcc, bcc, hcp, diamond, graphite, rock_salt, zincblende, wurtzite, fluorite, cesium_chloride, perovskite, corundum, rutile, spinel, baddeleyite.
Available 2D prototypes: graphene, h-BN, MoS2, WS2, MoSe2, black_phosphorus.

Known amorphous compositions in library: SiO2, Si, Al2O3, HfO2, Si3N4, GeO2.

If the request is ambiguous or impossible, return: {"type": "unknown", "error": "explanation"}"""

        response = requests.post(
            '%s/chat/completions' % api_base,
            headers={
                'Authorization': 'Bearer %s' % api_key,
                'Content-Type': 'application/json',
            },
            json={
                'model': os.environ.get('OPENAI_MODEL', 'gpt-4o-mini'),
                'messages': [
                    {'role': 'system', 'content': system_prompt},
                    {'role': 'user', 'content': text},
                ],
                'temperature': 0.1,
                'max_tokens': 500,
            },
            timeout=15,
        )

        if response.status_code != 200:
            return None

        import json
        result = response.json()
        content = result['choices'][0]['message']['content'].strip()

        # Strip markdown code blocks if present
        if content.startswith('```'):
            content = re.sub(r'^```\w*\n?', '', content)
            content = re.sub(r'\n?```$', '', content)

        parsed = json.loads(content)

        if parsed.get('type') == 'unknown':
            return None

        return ParsedRequest(
            spec_type=parsed.get('type', 'unknown'),
            specs=[parsed],
            description='LLM parsed: %s' % json.dumps(parsed, ensure_ascii=False),
            confidence=0.7,
            method='llm',
        )

    except Exception:
        return None


if __name__ == '__main__':
    # Test cases
    test_inputs = [
        'Si',
        '生成一个Si晶体',
        'SiO2非晶',
        '生成amorphous SiO2',
        'Si/SiO2异质结',
        'TiN(100)/HfO2界面',
        'graphene@Pt',
        'Si纳米颗粒 半径5',
        'Si纳米线 半径3 高度20',
        'Si薄膜 厚度8',
        'BaTiO3 3x3x3超胞',
        'graphene',
        'h-BN',
        'MoS2',
    ]

    for text in test_inputs:
        result = parse_natural_language(text)
        print('Input:  %s' % text)
        print('  Type:  %s (confidence=%.2f, method=%s)' % (
            result.spec_type, result.confidence, result.method))
        print('  Desc:  %s' % result.description)
        print('  Specs: %s' % result.specs)
        print()
