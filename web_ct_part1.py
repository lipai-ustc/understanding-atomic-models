"""
web_ct.py - Crystal Toolkit version of the Atomic Structure Viewer.
"""
import dash
from dash import dcc, html, Input, Output, State, callback, no_update, ALL
from collections import defaultdict
import dash_bootstrap_components as dbc
import tempfile, os, json
import numpy as np
from scipy.spatial.distance import cdist
from pathlib import Path
import crystal_toolkit.components as ctc
import logging
logging.getLogger('pymatgen').setLevel(logging.ERROR)
logging.getLogger('crystal_toolkit').setLevel(logging.ERROR)
import warnings
warnings.filterwarnings('ignore')
from pymatgen.core import Structure
import sys
import os
# Suppress CrystalNN and pymatgen warnings before any imports
os.environ['PYTHONWARNINGS'] = 'ignore'
SRC = Path(__file__).resolve().parent / 'src'
sys.path.insert(0, str(SRC))
from api import understand
from structure_generator import (
    CrystalSpec, AmorphousSpec, HeterojunctionSpec, NanostructureSpec, SheetSpec,
    generate_crystal, generate_amorphous, generate_heterojunction,
    generate_nanostructure, generate_sheet,
)
from structure_segmenter import segment_and_describe
from structure_library import StructureLibrary
from nl_parser import parse_natural_language
from region_extractor import extract_region, region_to_cif_string

app = dash.Dash(__name__, external_stylesheets=[dbc.themes.BOOTSTRAP],
                title='Atomic Structure Viewer', suppress_callback_exceptions=True)
_library = None

def get_library():
    global _library
    if _library is None:
        _library = StructureLibrary(); _library.index()
    return _library

REGION_COLORS = ['#4E79A7','#F28E2B','#E15759','#76B7B2','#59A14F',
                 '#EDC948','#B07AA1','#FF9DA7','#9C755F','#BAB0AC']

# ---- Inline CSS ----
CSS = """<style>
.result-row{padding:4px 8px;margin:2px 0;font-size:.85rem;color:#334155;border-bottom:1px solid #f1f5f9}
.result-row b{color:#64748b;font-weight:500;margin-right:8px}
.region-card{padding:8px;margin:4px 0;border:1px solid #e2e8f0;border-radius:6px;font-size:.82rem;cursor:pointer}
.region-card:hover{border-color:#3b82f6;background:#f8fafc}
.region-card.active{border-color:#3b82f6;background:#eff6ff}
.region-dot{width:12px;height:12px;border-radius:50%;margin-right:8px;display:inline-block;flex-shrink:0}
.region-name{font-weight:600;color:#334155}
.feature-tag{display:inline-block;padding:2px 8px;margin:2px 4px 2px 0;background:#dbeafe;color:#1e40af;border-radius:4px;font-size:.78rem}
.bond-row{display:inline-block;padding:2px 8px;margin:2px 4px 2px 0;background:#fef3c7;color:#92400e;border-radius:4px;font-size:.78rem}
/* Flex layout: left panel fixed width, right panel fills remaining */
#_dash-app-content{max-width:100%!important;padding:0!important}
.main-row{display:flex;flex-wrap:nowrap;align-items:flex-start;min-height:calc(100vh - 40px)}
.panel-left{width:370px;flex-shrink:0;max-height:calc(100vh - 40px);overflow-y:auto;padding:8px 12px;border-right:1px solid #e2e8f0}
.panel-mid{width:370px;flex-shrink:0;max-height:calc(100vh - 40px);overflow-y:auto;padding:8px 12px;border-right:1px solid #e2e8f0}
.panel-right{flex:1;min-width:500px;padding:8px 12px;display:flex;flex-direction:column}
.viewer-box{flex:1;min-height:0;border:1px solid #e2e8f0;border-radius:8px;overflow:hidden;background:#fff;height:calc(100vh - 70px)}
</style>"""
ts = '<!DOCTYPE html>\n<html>\n<head>{%metas%}<title>{%title%}</title>{%favicon%}\n{%css%}\n' + CSS + '\n</head>\n<body>{%app_entry%}\n<footer>{%config%}{%scripts%}{%renderer%}</footer>\n</body>\n</html>'
app.index_string = ts

# ---- EN data for bonding ----
ELECTRONEGATIVITY = {
    'H':2.20,'Li':0.98,'Be':1.57,'B':2.04,'C':2.55,'N':3.04,'O':3.44,'F':3.98,
    'Na':0.93,'Mg':1.31,'Al':1.61,'Si':1.90,'P':2.19,'S':2.58,'Cl':3.16,
    'K':0.82,'Ca':1.00,'Sc':1.36,'Ti':1.54,'V':1.63,'Cr':1.66,'Mn':1.55,
    'Fe':1.83,'Co':1.88,'Ni':1.91,'Cu':1.90,'Zn':1.65,'Ga':1.81,'Ge':2.01,
    'As':2.18,'Se':2.55,'Br':2.96,'Rb':0.82,'Sr':0.95,'Y':1.22,'Zr':1.33,
    'Nb':1.60,'Mo':2.16,'Ru':2.20,'Rh':2.28,'Pd':2.20,'Ag':1.93,'Cd':1.69,
    'In':1.78,'Sn':1.96,'Sb':2.05,'Te':2.10,'I':2.66,'Cs':0.79,'Ba':0.89,
    'La':1.10,'Hf':1.30,'Ta':1.50,'W':2.36,'Re':1.90,'Os':2.20,'Ir':2.20,
    'Pt':2.28,'Au':2.54,'Hg':2.00,'Tl':1.62,'Pb':2.33,'Bi':2.02,
}
METALS = {'Cu','W','Co','Fe','Ni','Au','Ag','Al','Pt','Pd','Ti','Zr','Hf','V','Nb','Ta','Cr','Mo','Mn','Zn','Ru','Rh','Os','Ir','Re','Cd','Hg'}

def _all_bond_pairs(structure):
    """Return element pairs that actually bond in this structure."""
    from structure_classifier import adaptive_cutoff
    cutoff = adaptive_cutoff(structure)
    all_nbrs = structure.get_all_neighbors(cutoff)

    # Count which element pairs actually appear as bond neighbors
    pair_counts = defaultdict(int)
    for i, nbrs in enumerate(all_nbrs):
        sp_i = structure[i].specie.symbol
        for n in nbrs:
            sp_j = n.specie.symbol
            key = tuple(sorted([sp_i, sp_j]))
            pair_counts[key] += 1

    if not pair_counts:
        return [('?', '未知')]

    # Sort by bond count (most bonds first)
    pairs = []
    for (a, b), count in sorted(pair_counts.items(), key=lambda x: -x[1]):
        if a == b:
            if a in METALS:
                bt = '金属键'
            elif a in {'Si','Ge','C'}:
                bt = '共价键'
            else:
                en = ELECTRONEGATIVITY.get(a, 2.0)
                bt = '金属键' if en < 1.8 else '共价键'
        else:
            diff = abs(ELECTRONEGATIVITY.get(a,2.0) - ELECTRONEGATIVITY.get(b,2.0))
            if diff > 1.7: bt = '离子键'
            elif diff > 1.0: bt = '极性共价键'
            elif diff > 0.5:
                bt = '金属键' if a in METALS and b in METALS else '弱极性键'
            else: bt = '共价键'
        pairs.append((f"{a}–{b}", bt))

    return pairs

# ---- Viewer component cache (keyed by structure id) ----
_viewer_cache = {}

def _structure_to_compact(structure):
    """Convert structure to a compact JSON-serializable dict."""
    lattice = structure.lattice
    species = [site.specie.symbol for site in structure]
    coords = [site.coords.tolist() for site in structure]  # Cartesian
    frac_coords = [site.frac_coords.tolist() for site in structure]
    return {
        'lattice': {
            'a': lattice.a, 'b': lattice.b, 'c': lattice.c,
            'alpha': lattice.alpha, 'beta': lattice.beta, 'gamma': lattice.gamma,
            'matrix': lattice.matrix.tolist(),
        },
        'species': species,
        'coords': coords,
        'frac_coords': frac_coords,
        'n_atoms': len(structure),
        'formula': str(structure.composition.reduced_formula),
    }

def _structure_from_compact(data):
    """Reconstruct pymatgen Structure from compact dict."""
    from pymatgen.core import Lattice
    lattice = Lattice.from_parameters(
        data['lattice']['a'], data['lattice']['b'], data['lattice']['c'],
        data['lattice']['alpha'], data['lattice']['beta'], data['lattice']['gamma'],
    )
    species = data['species']
    coords = data['frac_coords']
    return Structure(lattice, species, coords)



def _get_cached_viewer(structure, cache_key):
    """Return a CrystalToolkit component from cache or build + cache it."""
    global _viewer_cache
    if cache_key in _viewer_cache:
        return _viewer_cache[cache_key]
    comp = ctc.StructureMoleculeComponent(
        structure, id='structure-viewer',
        bonding_strategy='MinimumDistanceNN',
        scene_settings={'enableZoom': True, 'defaultZoom': 1.2, 'orthographic': True, 'showExportControl': False},
    )
    _viewer_cache[cache_key] = comp
    # Limit cache size
    if len(_viewer_cache) > 20:
        oldest = next(iter(_viewer_cache))
        del _viewer_cache[oldest]
    return comp

# ===== LAYOUT =====
app.layout = html.Div([
    # Header
    html.Div(style={'padding':'8px 16px','borderBottom':'1px solid #e2e8f0','backgroundColor':'#f8fafc'}, children=[
        html.Div(className="d-flex justify-content-between align-items-center", children=[
            dbc.Tabs([
                dbc.Tab(label="解析结构", tab_id="analyze"),
                dbc.Tab(label="生成结构", tab_id="generate"),
            ], id='main-tabs', active_tab='analyze'),
            html.Small(id="lib-status", className="text-muted"),
        ]),
    ]),

    # Main content row (flex)
    html.Div(className="main-row", children=[
        # === LEFT PANEL: fixed width ===
        html.Div(className="panel-left", children=[

            # Analyze tab content
            html.Div(id='panel-analyze', children=[
                html.Div(className="fw-semibold mb-1 mt-2", children="上传结构文件"),
                dcc.Upload(id='upload-cif', children=html.Div([
                    html.Div("拖放 CIF 文件到此处或点击选择", style={'fontSize':'0.85rem','color':'#64748b'}),
                    html.Small("支持 .cif .poscar .vasp 格式", style={'color':'#94a3b8','fontSize':'0.72rem'}),
                ]), style={'width':'100%','padding':'20px','borderWidth':'2px','borderStyle':'dashed','borderColor':'#cbd5e1','borderRadius':'8px','textAlign':'center','cursor':'pointer','backgroundColor':'#f8fafc'}, multiple=False),
                html.Div(id='upload-status', className="mt-2 small"),

                html.Div(id='analysis-results', style={'display':'none'}, children=[
                    html.Hr(),
                    html.Div(className="fw-semibold mb-1", children="基本信息"),
                    html.Div(id='result-name', className="result-row"),
                    html.Div(id='result-classification', className="result-row"),
                    html.Div(id='result-type', className="result-row"),
                    html.Div(id='result-composition', className="result-row"),
                    html.Div(id='result-sg', className="result-row"),
                    html.Div(id='result-bonding', className="result-row"),
                    html.Div(id='result-shape', className="result-row"),
                    html.Hr(),
                    html.Div(className="fw-semibold mb-1", children="描述"),
                    html.Div(id='result-description', className="p-2 rounded small", style={'backgroundColor':'#f1f5f9','color':'#334155','lineHeight':'1.5'}),
                    html.Hr(),
                    html.Div(className="fw-semibold mb-1", children="关键特征"),
                    html.Div(id='result-features'),
                ]),
            ]),

            # Generate tab content
            html.Div(id='panel-generate', style={'display':'none'}, children=[
                html.Div(className="fw-semibold mb-1 mt-2", children="自然语言输入"),
                dbc.Textarea(id='gen-input', rows=3, placeholder="Si / SiO2非晶 / Si/SiO2异质结 / Si纳米颗粒"),
                dbc.Button("生成结构", id='btn-generate', color="primary", className="mt-2 me-2"),
                dbc.Button("预览解析", id='btn-preview', color="secondary", outline=True, className="mt-2"),
                html.Div(id='gen-status', className="mt-2 small"),
                html.Hr(),
                html.Div(id='gen-results', style={'display':'none'}, children=[
                    html.Div(className="fw-semibold mb-1", children="生成结果"),
                    html.Div(id='gen-result-name', className="result-row"),
                    html.Div(id='gen-result-natoms', className="result-row"),
                    html.Div(id='gen-result-lattice', className="result-row"),
                    html.Div(id='gen-result-description', className="result-row"),
                ]),
            ]),
        ]),

        # === RIGHT PANEL: flex-fill ===
        html.Div(id='panel-mid-container', style={'display':'none','width':'370px','flexShrink':'0','maxHeight':'calc(100vh - 40px)','overflowY':'auto','padding':'8px 12px','borderRight':'1px solid #e2e8f0'}, children=[
            html.Div(className="fw-semibold mb-1 mt-1", children="完整结构"),
            html.Div(id='region-full-card'),
            html.Hr(),
            html.Div(className="fw-semibold mb-1", children="结构拆分"),
            html.Div(id='region-list'),
            html.Hr(),
            html.Div(className="fw-semibold mb-1", children="组分组合"),
            html.Div(id='region-combos'),
        ]),
        html.Div(className="panel-right", children=[
            html.Div(id='viewer-container', className="viewer-box", children=[
                html.Div("上传 CIF 文件以查看结构", id='viewer-placeholder',
                    style={'textAlign':'center','padding':'100px 20px','color':'#94a3b8'})
            ]),
            html.Div(id='viewer-label', className="mt-1 text-center"),
        ]),
    ]),

    dcc.Store(id='current-structure', storage_type='memory'),
    dcc.Store(id='session-name', storage_type='memory'),
    dcc.Store(id='region-data', storage_type='memory'),
    dcc.Store(id='current-region', data=-1, storage_type='memory'),
    dcc.Store(id='download-data', storage_type='memory'),
])


# ===== Tab switching =====
@callback(
    Output('panel-analyze', 'style'),
    Output('panel-generate', 'style'),
    Input('main-tabs', 'active_tab'),
)
def switch_panel(tab):
    if tab == 'generate':
        return {'display':'none'}, {'display':'block'}
    return {'display':'block'}, {'display':'none'}


# ===== Library status =====
@callback(
    Output('lib-status', 'children'),
    Input('main-tabs', 'active_tab'),
)
def init_lib(_):
    return f"库: {len(get_library().entries)} 结构"


# ===== Upload =====
@callback(
    Output('upload-status', 'children'),
    Output('upload-status', 'className'),
    Output('current-structure', 'data'),
    Output('session-name', 'data'),
    Input('upload-cif', 'contents'),
    State('upload-cif', 'filename'),
)
def handle_upload(contents, filename):
    if contents is None:
        return no_update, no_update, no_update, no_update
    import base64
    _, content_string = contents.split(',')
    decoded = base64.b64decode(content_string)
    suffix = Path(filename).suffix.lower()
    if suffix not in ('.cif', '.mcif', '.poscar', '.vasp', '.xsd'):
        return f"不支持格式: {suffix}", "text-danger", no_update, no_update
    with tempfile.NamedTemporaryFile(suffix=suffix, delete=False) as tmp:
        tmp.write(decoded); tmp_path = tmp.name
    try:
        structure = Structure.from_file(tmp_path)
    except Exception as e:
        os.unlink(tmp_path)
        return f"解析失败: {e}", "text-danger", no_update, no_update
    os.unlink(tmp_path)
    name = Path(filename).stem
    # Store only essential data, not the full pymatgen dict (saves ~30% size)
    struct_data = _structure_to_compact(structure)
    return (
        html.Span(["已上传: ", html.B(name), f" ({len(structure)} atoms)"]),
        "text-success",
        struct_data,
        {'name': name, 'n_atoms': len(structure), 'formula': str(structure.composition.reduced_formula)},
    )


# ===== Render 3D viewer (with caching for speed) =====
@callback(
    Output('viewer-container', 'children'),
    Output('viewer-label', 'children'),
    Input('current-structure', 'data'),
    Input('current-region', 'data'),
    State('region-data', 'data'),
)
def render_structure(struct_dict, current_region, region_data_json):
    if struct_dict is None:
        return (
            html.Div("上传 CIF 文件以查看结构",
                style={'textAlign':'center','padding':'100px 20px','color':'#94a3b8'}),
            "",
        )

    structure = _structure_from_compact(struct_dict)
    display_structure = structure
    cache_key = f"full_{id(structure)}"
    label = "完整结构"

    if current_region is not None and current_region >= 0 and region_data_json:
        try:
            regions_data = json.loads(region_data_json)
            if current_region < len(regions_data):
                indices = regions_data[current_region].get('indices', [])
                compound = regions_data[current_region].get('compound', f'region_{current_region}')
                if indices:
                    extracted = extract_region(structure, indices)
                    if extracted:
                        display_structure = extracted
                        cache_key = f"region_{current_region}_{id(extracted)}"
                        label = compound
        except Exception:
            pass

    comp = _get_cached_viewer(display_structure, cache_key)
    return (
        comp.layout(),
        html.Small(label, className="text-muted"),
    )


# ===== Analysis =====
@callback(
    Output('analysis-results', 'style'),
    Output('result-name', 'children'),
    Output('result-classification', 'children'),
    Output('result-type', 'children'),
    Output('result-composition', 'children'),
    Output('result-sg', 'children'),
    Output('result-bonding', 'children'),
    Output('result-shape', 'children'),
    Output('result-description', 'children'),
    Output('result-features', 'children'),
    Output('region-full-card', 'children'),
    Output('region-list', 'children'),
    Output('region-combos', 'children'),
    Output('region-data', 'data'),
    Output('panel-mid-container', 'style'),
    Input('current-structure', 'data'),
    State('session-name', 'data'),
)
def run_analysis(struct_dict, session):
    hidden = {'display': 'none'}
    if struct_dict is None:
        return hidden,'','','','','','','','','','','','','','',''

    structure = _structure_from_compact(struct_dict)
    name = session.get('name','unknown') if session else 'unknown'
    try:
        desc = understand(structure, name=name)
        seg = segment_and_describe(structure)
    except Exception as e:
        return ({'display':'block'},'',f"分析失败: {e}",'','','','','','','','','','')

    regions = seg.get('regions', [])

    # Classification: multi-region → 非均相; single-region → 晶态 or 非晶态
    if len(regions) >= 2:
        classification_display = '非均相'
    elif desc.classification == 'amorphous':
        classification_display = '非晶态'
    else:
        classification_display = '晶态'

    # All bond pairs (including same-element)
    bond_pairs = _all_bond_pairs(structure)
    bonding_div = html.Span([html.B("成键:"), " ",
        *[html.Span(f"{p} {t}", className="bond-row") for p,t in bond_pairs]
    ])

    sg_str = '-'
    if desc.spacegroup_symbol:
        sg_str = f"{desc.spacegroup_symbol} (#{desc.spacegroup_number})"
        if desc.crystal_system:
            sg_str += f" · {desc.crystal_system}"
    comp_str = f"{desc.composition} · {desc.n_atoms} atoms"

    features_div = [html.Span(f, className="feature-tag") for f in (desc.key_features or [])] if (desc.key_features) else html.Span("—", className="text-muted small")

    full_card_div = []
    region_list_div = []
    combo_list_div = []
    region_data = []

    if len(regions) >= 2:
        # "全部" card — full structure
        total_atoms = sum(r.get('n_atoms',0) for r in regions)
        full_card_div.append(html.Div([
            html.Div(className="d-flex align-items-center mb-1", children=[
                html.Span(className="region-dot", style={'backgroundColor':'#64748b'}),
                html.Span("全部", className="region-name"),
                html.Span("全部", id={'type':'region-status','index':-1}, style={'fontSize':'0.7rem','color':'#94a3b8','marginLeft':'auto'}),
            ]),
            html.Div(f"{total_atoms} atoms · 完整结构", style={'fontSize':'0.8rem','color':'#64748b'}),
            html.Div(className="text-end mt-1", children=[
                html.Button("下载 CIF", id={'type':'btn-dl-region','index':-1}, className="btn btn-sm btn-outline-secondary", style={'fontSize':'0.7rem','padding':'1px 8px'}),
            ]),
        ], className="region-card", id={'type':'region-card','index':-1}, n_clicks=0))

        # Individual region cards
        for i, r in enumerate(regions):
            color = REGION_COLORS[i % len(REGION_COLORS)]
            comp_items = [f"{el}:{cnt}" for el, cnt in sorted(r.get('composition',{}).items())]
            comp_str_r = ', '.join(comp_items) if comp_items else '?'

            region_list_div.append(html.Div([
                html.Div(className="d-flex align-items-center mb-1", children=[
                    html.Span(className="region-dot", style={'backgroundColor': color}),
                    html.Span(r.get('compound', f'Region {i+1}'), className="region-name"),
                    html.Span("region", id={'type':'region-status','index':i}, style={'fontSize':'0.7rem','color':'#94a3b8','marginLeft':'auto'}),
                ]),
                html.Div(f"{r.get('n_atoms',0)} atoms · {comp_str_r} · {r.get('shape','?')} · {r.get('crystallinity','?')} · CN={r.get('cn_mean',0):.1f}", style={'fontSize':'0.8rem','color':'#64748b'}),
                html.Div(className="text-end mt-1", children=[
                    html.Button("下载 CIF", id={'type':'btn-dl-region','index':i}, className="btn btn-sm btn-outline-secondary", style={'fontSize':'0.7rem','padding':'1px 8px'}),
                ]),
            ], className="region-card", id={'type':'region-card','index':i},
               n_clicks=0))

            region_data.append({
                'compound': r.get('compound', f'Region {i+1}'),
                'indices': r.get('indices', []),
                'n_atoms': r.get('n_atoms', 0),
            })

        # Generate region combinations (pairs within 4 Angstrom)  
        for i in range(len(regions)):
            for j in range(i+1, len(regions)):
                ri, rj = regions[i], regions[j]
                # Check if any atom pair is within 4 A
                ci = np.array([structure[k].coords for k in ri['indices'][:50]])
                cj = np.array([structure[k].coords for k in rj['indices'][:50]])
                from scipy.spatial.distance import cdist
                if cdist(ci, cj).min() < 4.0:
                    combined_name = f"{ri['compound']}+{rj['compound']}"
                    combined_indices = ri['indices'] + rj['indices']
                    combo_n = len(combined_indices)
                    combo_list_div.append(html.Div([
                        html.Div(className="d-flex align-items-center mb-1", children=[
                            html.Span(className="region-dot", style={'backgroundColor': REGION_COLORS[i % len(REGION_COLORS)]}),
                            html.Span(className="region-dot", style={'backgroundColor': REGION_COLORS[j % len(REGION_COLORS)],'marginLeft':'-6px'}),
                            html.Span(combined_name, className="region-name"),
                            html.Span("点击查看", id={'type':'region-status','index':100+i*10+j}, style={'fontSize':'0.7rem','color':'#94a3b8','marginLeft':'auto'}),
                        ]),
                        html.Div(f"{combo_n} atoms · 组合结构", style={'fontSize':'0.8rem','color':'#64748b'}),
                        html.Div(className="text-end mt-1", children=[
                            html.Button("下载 CIF", id={'type':'btn-dl-region','index':100+i*10+j}, className="btn btn-sm btn-outline-secondary", style={'fontSize':'0.7rem','padding':'1px 8px'}),
                        ]),
                    ], className="region-card", id={'type':'region-card','index':100+i*10+j}, n_clicks=0))
                    # Store combo in region_data
                    region_data.append({
                        'compound': combined_name,
                        'indices': combined_indices,
                        'n_atoms': combo_n,
                    })

    else:
        region_list_div = html.Span("单一相，无需拆分", className="text-muted small")

    if not combo_list_div:
        combo_list_div = html.Span("无临近组分", className="text-muted small")

    # Region actions removed — "All" card serves as the full-structure button
    region_actions = ""

    # Build description
    desc_parts = [desc.description or '']
    if len(regions) >= 2:
        rd_parts = []
        for i, r in enumerate(regions):
            rd_parts.append(
                f"[区域{i+1}] {r.get('compound','?')}: {r.get('n_atoms',0)}原子, "
                f"{', '.join(f'{k}:{v}' for k,v in sorted(r.get('composition',{}).items()))}, "
                f"{r.get('crystallinity','?')}"
            )
        desc_parts.append("组分: " + "; ".join(rd_parts))
    full_desc = " | ".join(desc_parts)

    mid_style = {'display':'block','width':'370px','flexShrink':'0','maxHeight':'calc(100vh - 40px)','overflowY':'auto','padding':'8px 12px','borderRight':'1px solid #e2e8f0'} if len(regions) >= 2 else {'display':'none'}
    return (
        {'display':'block'},
        html.Span([html.B("名称:"), f" {desc.name}"]),
        html.Span([html.B("分类:"), f" {classification_display}"]),
        html.Span([html.B("类型:"), f" {desc.structure_type}"]),
        html.Span([html.B("组成:"), f" {comp_str}"]),
