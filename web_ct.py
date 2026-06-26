"""
web_ct.py - Crystal Toolkit version of the Atomic Structure Viewer.
Full i18n: Chinese / English.
"""
import dash
from dash import dcc, html, Input, Output, State, callback, no_update, ALL
from collections import defaultdict
import dash_bootstrap_components as dbc
import tempfile, os, json, logging, warnings, sys
import numpy as np
from scipy.spatial.distance import cdist
from pathlib import Path

os.environ['PYTHONWARNINGS'] = 'ignore'
logging.getLogger('pymatgen').setLevel(logging.ERROR)
logging.getLogger('crystal_toolkit').setLevel(logging.ERROR)
warnings.filterwarnings('ignore')

import crystal_toolkit.components as ctc
from pymatgen.core import Structure

SRC = Path(__file__).resolve().parent / 'src'
sys.path.insert(0, str(SRC))
from api import understand
from structure_generator import (CrystalSpec, AmorphousSpec, HeterojunctionSpec, NanostructureSpec, SheetSpec, generate_crystal, generate_amorphous, generate_heterojunction, generate_nanostructure, generate_sheet)
from structure_segmenter import segment_and_describe
from structure_library import StructureLibrary
from nl_parser import parse_natural_language
from region_extractor import extract_region, region_to_cif_string
from json_spec_parser import parse_json_spec
from assembly_engine import assemble as assemble_from_spec

app = dash.Dash(__name__, external_stylesheets=[dbc.themes.BOOTSTRAP], title='Atomic Structure Viewer', suppress_callback_exceptions=True)
_library = None

def get_library():
    global _library
    if _library is None: _library = StructureLibrary(); _library.index()
    return _library

REGION_COLORS = ['#4E79A7','#F28E2B','#E15759','#76B7B2','#59A14F','#EDC948','#B07AA1','#FF9DA7','#9C755F','#BAB0AC']

ELECTRONEGATIVITY = {'H':2.20,'Li':0.98,'Be':1.57,'B':2.04,'C':2.55,'N':3.04,'O':3.44,'F':3.98,'Na':0.93,'Mg':1.31,'Al':1.61,'Si':1.90,'P':2.19,'S':2.58,'Cl':3.16,'K':0.82,'Ca':1.00,'Sc':1.36,'Ti':1.54,'V':1.63,'Cr':1.66,'Mn':1.55,'Fe':1.83,'Co':1.88,'Ni':1.91,'Cu':1.90,'Zn':1.65,'Ga':1.81,'Ge':2.01,'As':2.18,'Se':2.55,'Br':2.96,'Rb':0.82,'Sr':0.95,'Y':1.22,'Zr':1.33,'Nb':1.60,'Mo':2.16,'Ru':2.20,'Rh':2.28,'Pd':2.20,'Ag':1.93,'Cd':1.69,'In':1.78,'Sn':1.96,'Sb':2.05,'Te':2.10,'I':2.66,'Cs':0.79,'Ba':0.89,'La':1.10,'Hf':1.30,'Ta':1.50,'W':2.36,'Re':1.90,'Os':2.20,'Ir':2.20,'Pt':2.28,'Au':2.54,'Hg':2.00,'Tl':1.62,'Pb':2.33,'Bi':2.02}
METALS = {'Cu','W','Co','Fe','Ni','Au','Ag','Al','Pt','Pd','Ti','Zr','Hf','V','Nb','Ta','Cr','Mo','Mn','Zn','Ru','Rh','Os','Ir','Re','Cd','Hg'}

# ===== TRANSLATION DICTIONARY =====
T = {'zh':{}, 'en':{}}
T['zh']['tab_analyze']='解析结构'; T['en']['tab_analyze']='Analyze'
T['zh']['tab_generate']='生成结构'; T['en']['tab_generate']='Generate'
T['zh']['upload_label']='上传结构文件'; T['en']['upload_label']='Upload Structure File'
T['zh']['upload_hint']='拖放 CIF 文件到此处或点击选择'; T['en']['upload_hint']='Drop CIF file here or click to select'
T['zh']['upload_formats']='支持 .cif .poscar .vasp 格式'; T['en']['upload_formats']='Supports .cif .poscar .vasp formats'
T['zh']['upload_ok']='已上传'; T['en']['upload_ok']='Uploaded'
T['zh']['unsupported_format']='不支持格式'; T['en']['unsupported_format']='Unsupported format'
T['zh']['parse_failed']='解析失败'; T['en']['parse_failed']='Parse failed'
T['zh']['basic_info']='基本信息'; T['en']['basic_info']='Basic Info'
T['zh']['name_label']='名称'; T['en']['name_label']='Name'
T['zh']['classification_label']='分类'; T['en']['classification_label']='Classification'
T['zh']['type_label']='类型'; T['en']['type_label']='Type'
T['zh']['composition_label']='组成'; T['en']['composition_label']='Composition'
T['zh']['space_group']='空间群'; T['en']['space_group']='Space Group'
T['zh']['bonding']='成键'; T['en']['bonding']='Bonding'
T['zh']['shape']='形状'; T['en']['shape']='Shape'
T['zh']['description']='描述'; T['en']['description']='Description'
T['zh']['key_features']='关键特征'; T['en']['key_features']='Key Features'
T['zh']['structure_split']='结构拆分'; T['en']['structure_split']='Region Split'
T['zh']['full_structure_section']='完整结构'; T['en']['full_structure_section']='Full Structure'
T['zh']['region_combos']='组分组合'; T['en']['region_combos']='Region Combinations'
T['zh']['single_phase']='单一相，无需拆分'; T['en']['single_phase']='Single phase, no split needed'
T['zh']['no_adjacent']='无临近组分'; T['en']['no_adjacent']='No adjacent regions'
T['zh']['atoms_unit']='个原子'; T['en']['atoms_unit']='atoms'
T['zh']['combo_struct']='组合结构'; T['en']['combo_struct']='Combined'
T['zh']['current_label']='当前'; T['en']['current_label']='Active'
T['zh']['click_view']='点击查看'; T['en']['click_view']='View'
T['zh']['download_cif']='下载 CIF'; T['en']['download_cif']='Download CIF'
T['zh']['view_full']='完整结构'; T['en']['view_full']='Full Structure'
T['zh']['nl_input']='自然语言输入'; T['en']['nl_input']='Natural Language Input'
T['zh']['btn_generate']='生成结构'; T['en']['btn_generate']='Generate'
T['zh']['btn_preview']='预览解析'; T['en']['btn_preview']='Preview Parse'
T['zh']['gen_results']='生成结果'; T['en']['gen_results']='Result'
T['zh']['gen_failed']='生成失败'; T['en']['gen_failed']='Generation failed'
T['zh']['input_required']='请输入结构描述'; T['en']['input_required']='Please enter a description'
T['zh']['no_parse']='无法理解'; T['en']['no_parse']='Cannot understand'
T['zh']['placeholder']='上传 CIF 文件以查看结构'; T['en']['placeholder']='Upload a CIF file to view structure'
T['zh']['drag_hint']='拖拽旋转 · 滚轮缩放 · 右键平移'; T['en']['drag_hint']='Drag to rotate · Scroll to zoom · Right-drag to pan'
T['zh']['amorphous']='非晶态'; T['en']['amorphous']='Amorphous'
T['zh']['crystalline']='晶态'; T['en']['crystalline']='Crystalline'
T['zh']['heterogeneous']='非均相'; T['en']['heterogeneous']='Heterogeneous'
T['zh']['gen_name']='名称'; T['en']['gen_name']='Name'
T['zh']['gen_natoms']='原子数'; T['en']['gen_natoms']='Atoms'
T['zh']['gen_cell']='晶胞'; T['en']['gen_cell']='Cell'
T['zh']['gen_comp']='组成'; T['en']['gen_comp']='Composition'
T['zh']['gen_no_spec']='无有效规格'; T['en']['gen_no_spec']='No valid specification'
T['zh']['gen_unsupported']='不支持类型: {t}'; T['en']['gen_unsupported']='Unsupported type: {t}'
T['zh']['metallic']='金属键'; T['en']['metallic']='Metallic'
T['zh']['covalent']='共价键'; T['en']['covalent']='Covalent'
T['zh']['polar_covalent']='极性共价键'; T['en']['polar_covalent']='Polar Covalent'
T['zh']['ionic']='离子键'; T['en']['ionic']='Ionic'
T['zh']['weak_polar']='弱极性键'; T['en']['weak_polar']='Weak Polar'
T['zh']['bond_unknown']='未知'; T['en']['bond_unknown']='Unknown'
T['zh']['gen_success_fmt']='生成: {desc}'; T['en']['gen_success_fmt']='Generated: {desc}'
T['zh']['parse_preview_fmt']='解析: {spec} : {desc} (置信度: {conf:.0%})'; T['en']['parse_preview_fmt']='Parsed: {spec} : {desc} (confidence: {conf:.0%})'
T['zh']['region_label']='区域'; T['en']['region_label']='Region'
T['zh']['components_label']='组分: '; T['en']['components_label']='Components: '

def _(lang, key, **kwargs):
    s = T.get(lang, T['zh']).get(key, T['zh'].get(key, key))
    if kwargs: return s.format(**kwargs)
    return s

# ===== CSS =====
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
#_dash-app-content{max-width:100%!important;padding:0!important}
.main-row{display:flex;flex-wrap:nowrap;align-items:flex-start;min-height:calc(100vh - 40px)}
.panel-left{width:370px;flex-shrink:0;max-height:calc(100vh - 40px);overflow-y:auto;padding:8px 12px;border-right:1px solid #e2e8f0}
.panel-mid{width:370px;flex-shrink:0;max-height:calc(100vh - 40px);overflow-y:auto;padding:8px 12px;border-right:1px solid #e2e8f0}
.panel-right{flex:1;min-width:500px;padding:8px 12px;display:flex;flex-direction:column}
.viewer-box{flex:1;min-height:0;border:1px solid #e2e8f0;border-radius:8px;overflow:hidden;background:#fff;height:calc(100vh - 70px)}
</style>"""

app.index_string = '<!DOCTYPE html>\n<html>\n<head>{%metas%}<title>{%title%}</title>{%favicon%}\n{%css%}\n'+CSS+'\n</head>\n<body>{%app_entry%}\n<footer>{%config%}{%scripts%}{%renderer%}</footer>\n</body>\n</html>'

# ===== HELPERS =====
_viewer_cache = {}

def _structure_to_compact(structure):
    lattice = structure.lattice
    species = [site.specie.symbol for site in structure]
    frac_coords = [site.frac_coords.tolist() for site in structure]
    return {'lattice':{'a':lattice.a,'b':lattice.b,'c':lattice.c,'alpha':lattice.alpha,'beta':lattice.beta,'gamma':lattice.gamma,'matrix':lattice.matrix.tolist()},'species':species,'frac_coords':frac_coords,'n_atoms':len(structure),'formula':str(structure.composition.reduced_formula)}

def _structure_from_compact(data):
    from pymatgen.core import Lattice
    lat_data = data['lattice']
    if 'matrix' in lat_data:
        lattice = Lattice(lat_data['matrix'])
    else:
        lattice = Lattice.from_parameters(lat_data['a'],lat_data['b'],lat_data['c'],lat_data['alpha'],lat_data['beta'],lat_data['gamma'])
    return Structure(lattice, data['species'], data['frac_coords'])

def _get_cached_viewer(structure, cache_key):
    global _viewer_cache
    if cache_key in _viewer_cache: return _viewer_cache[cache_key]
    comp = ctc.StructureMoleculeComponent(structure, id='structure-viewer', bonding_strategy='MinimumDistanceNN', scene_settings={'enableZoom':True,'defaultZoom':1.2,'orthographic':True,'showExportControl':False})
    _viewer_cache[cache_key] = comp
    if len(_viewer_cache) > 20: del _viewer_cache[next(iter(_viewer_cache))]
    return comp

def _all_bond_pairs(structure):
    from structure_classifier import adaptive_cutoff
    cutoff = adaptive_cutoff(structure)
    all_nbrs = structure.get_all_neighbors(cutoff)
    pair_counts = defaultdict(int)
    for i, nbrs in enumerate(all_nbrs):
        sp_i = structure[i].specie.symbol
        for n in nbrs:
            key = tuple(sorted([sp_i, n.specie.symbol]))
            pair_counts[key] += 1
    if not pair_counts: return [('?',T['zh']['bond_unknown'])]
    pairs = []
    for (a, b), count in sorted(pair_counts.items(), key=lambda x: -x[1]):
        if a == b:
            bt = 'metallic' if a in METALS else 'covalent'
        else:
            diff = abs(ELECTRONEGATIVITY.get(a,2.0)-ELECTRONEGATIVITY.get(b,2.0))
            bt = 'ionic' if diff>1.7 else ('polar_covalent' if diff>1.0 else ('metallic' if a in METALS and b in METALS else 'covalent'))
        pairs.append((f"{a}-{b}", bt))
    return pairs

# ===== LAYOUT =====
# Use default zh at layout build time; callbacks update on language switch
L = lambda k: _('zh', k)

app.layout = html.Div([
    html.Div(style={'padding':'8px 16px','borderBottom':'1px solid #e2e8f0','backgroundColor':'#f8fafc'}, children=[
        html.Div(className="d-flex justify-content-between align-items-center", children=[
            dbc.Tabs([
                dbc.Tab(label=L('tab_analyze'), tab_id="analyze", id='tab-analyze'),
                dbc.Tab(label=L('tab_generate'), tab_id="generate", id='tab-generate'),
            ], id='main-tabs', active_tab='analyze'),
            html.Button('中文/EN', id="lang-btn", style={"cursor":"pointer","fontSize":"0.75rem","color":"#64748b","background":"none","border":"1px solid #e2e8f0","borderRadius":"4px","padding":"2px 8px"}, n_clicks=0),
        ]),
    ]),
    html.Div(className="main-row", children=[
        html.Div(className="panel-left", children=[
            html.Div(id='panel-analyze', children=[
                html.Div(className="fw-semibold mb-1 mt-2", id="upload-section-label", children=L('upload_label')),
                dcc.Upload(id='upload-cif', children=html.Div([
                    html.Div(L('upload_hint'), id='upload-hint-text', style={'fontSize':'0.85rem','color':'#64748b'}),
                    html.Small(L('upload_formats'), id='upload-formats-text', style={'color':'#94a3b8','fontSize':'0.72rem'}),
                ]), style={'width':'100%','padding':'20px','borderWidth':'2px','borderStyle':'dashed','borderColor':'#cbd5e1','borderRadius':'8px','textAlign':'center','cursor':'pointer','backgroundColor':'#f8fafc'}, multiple=False),
                html.Div(id='upload-status', className="mt-2 small"),
                html.Div(id='analysis-results', style={'display':'none'}, children=[
                    html.Hr(),
                    html.Div(className="fw-semibold mb-1", id="basic-info-label", children=L('basic_info')),
                    html.Div(id='result-name', className="result-row"),
                    html.Div(id='result-classification', className="result-row"),
                    html.Div(id='result-type', className="result-row"),
                    html.Div(id='result-composition', className="result-row"),
                    html.Div(id='result-sg', className="result-row"),
                    html.Div(id='result-bonding', className="result-row"),
                    html.Div(id='result-shape', className="result-row"),
                    html.Hr(),
                    html.Div(className="fw-semibold mb-1", id="desc-label", children=L('description')),
                    html.Div(id='result-description', className="p-2 rounded small", style={'backgroundColor':'#f1f5f9','color':'#334155','lineHeight':'1.5'}),
                    html.Hr(),
                    html.Div(className="fw-semibold mb-1", id="features-label", children=L('key_features')),
                    html.Div(id='result-features'),
                ]),
            ]),
            html.Div(id='panel-generate', style={'display':'none'}, children=[
                html.Div(className="fw-semibold mb-1 mt-2", id="nl-input-label", children=L('nl_input')),
                dbc.Textarea(id='gen-input', rows=3, placeholder="Si / SiO2 / Si/SiO2 heterojunction / Si nanoparticle"),
                html.Div(className="mt-1", children=[
                    html.A("📥 Download Prompt for JSON",
                           href="/static/PROMPT_FOR_JSON.md",
                           download="PROMPT_FOR_JSON.md",
                           style={'color':'#3b82f6','textDecoration':'none','fontSize':'0.8rem',
                                  'border':'1px solid #3b82f6','borderRadius':'4px','padding':'4px 10px',
                                  'display':'inline-block'}),
                    html.Small(" → paste to any LLM → get JSON → paste below to generate",
                           style={'color':'#94a3b8','fontSize':'0.8rem'}),
                ]),
                dbc.Button(html.Span(L('btn_generate'),id="btn-gen-label"), id='btn-generate', color="primary", className="mt-2 me-2"),
                dbc.Button(html.Span(L('btn_preview'),id="btn-preview-label"), id='btn-preview', color="secondary", outline=True, className="mt-2"),
                html.Div(id='gen-status', className="mt-2 small"),
                html.Hr(),
                html.Div(id='gen-results', style={'display':'none'}, children=[
                    html.Div(className="fw-semibold mb-1", id="gen-results-label", children=L('gen_results')),
                    html.Div(id='gen-result-name', className="result-row"),
                    html.Div(id='gen-result-natoms', className="result-row"),
                    html.Div(id='gen-result-lattice', className="result-row"),
                    html.Div(id='gen-result-description', className="result-row"),
                ]),
            ]),
        ]),
        html.Div(id='panel-mid-container', style={'display':'none','width':'370px','flexShrink':'0','maxHeight':'calc(100vh - 40px)','overflowY':'auto','padding':'8px 12px','borderRight':'1px solid #e2e8f0'}, children=[
            html.Div(className="fw-semibold mb-1 mt-1", id="full-section-label", children=L('full_structure_section')),
            html.Div(id='region-full-card'),
            html.Hr(),
            html.Div(className="fw-semibold mb-1", id="split-label", children=L('structure_split')),
            html.Div(id='region-list'),
            html.Hr(),
            html.Div(className="fw-semibold mb-1", id="combos-label", children=L('region_combos')),
            html.Div(id='region-combos'),
        ]),
        html.Div(className="panel-right", children=[
            html.Div(id='viewer-placeholder', style={'textAlign':'center','padding':'100px 20px','color':'#94a3b8'}, children=L('placeholder')),
            html.Div(id='viewer-container', className="viewer-box", children=[]),
            html.Div(id='viewer-label', className="mt-1 text-center"),
            html.Div(html.Small(L('drag_hint'), id='drag-hint-text', className="text-muted"), className="mt-1 text-center"),
        ]),
    ]),
    dcc.Store(id='current-structure', storage_type='memory'),
    dcc.Store(id='session-name', storage_type='memory'),
    dcc.Store(id='region-data', storage_type='memory'),
    dcc.Store(id='current-region', data=-1, storage_type='memory'),
    dcc.Store(id='current-lang', data='zh', storage_type='session'),
    dcc.Store(id='gen-result-data', storage_type='memory'),
    dcc.Download(id='download-cif'),
])

# ===== CALLBACKS =====

# --- Language toggle ---
@callback(
    Output('lang-btn', 'children'),
    Output('current-lang', 'data'),
    Input('lang-btn', 'n_clicks'),
    State('current-lang', 'data'),
    prevent_initial_call=True,
)
def toggle_language(n_clicks, current_lang):
    if not n_clicks: return no_update, no_update
    if current_lang == 'en': return 'EN/中文', 'zh'
    return '中文/EN', 'en'

# --- Update all static text when language changes ---
@callback(
    Output('tab-analyze', 'label'),
    Output('tab-generate', 'label'),
    Output('upload-section-label', 'children'),
    Output('upload-hint-text', 'children'),
    Output('upload-formats-text', 'children'),
    Output('basic-info-label', 'children'),
    Output('desc-label', 'children'),
    Output('features-label', 'children'),
    Output('split-label', 'children'),
    Output('full-section-label', 'children'),
    Output('combos-label', 'children'),
    Output('nl-input-label', 'children'),
    Output('btn-gen-label', 'children'),
    Output('btn-preview-label', 'children'),
    Output('gen-results-label', 'children'),
    Output('drag-hint-text', 'children'),
    Input('current-lang', 'data'),
)
def update_ui_text(lang):
    l = lang or 'zh'
    return (_(l,'tab_analyze'),_(l,'tab_generate'),_(l,'upload_label'),
            _(l,'upload_hint'),_(l,'upload_formats'),_(l,'basic_info'),
            _(l,'description'),_(l,'key_features'),_(l,'structure_split'),
            _(l,'full_structure_section'),_(l,'region_combos'),_(l,'nl_input'),
            _(l,'btn_generate'),_(l,'btn_preview'),_(l,'gen_results'),
            _(l,'drag_hint'))

# --- Tab switching ---
@callback(Output('panel-analyze','style'),Output('panel-generate','style'),Input('main-tabs','active_tab'))
def switch_panel(tab):
    if tab=='generate': return {'display':'none'},{'display':'block'}
    return {'display':'block'},{'display':'none'}

# --- Upload ---
@callback(
    Output('upload-status','children'),Output('upload-status','className'),
    Output('current-structure','data'),Output('session-name','data'),
    Input('upload-cif','contents'),State('upload-cif','filename'),State('current-lang','data'),
)
def handle_upload(contents, filename, lang):
    if contents is None: return no_update,no_update,no_update,no_update
    import base64
    header,cs=contents.split(',');dec=base64.b64decode(cs)
    s=Path(filename).suffix.lower()
    if s not in('.cif','.mcif','.poscar','.vasp','.xsd'):
        return f"{_(lang,'unsupported_format')}: {s}","text-danger",no_update,no_update
    fd,tp=tempfile.mkstemp(suffix=s)
    try:
        os.write(fd,dec);os.close(fd)
        st=Structure.from_file(tp)
    except Exception as e:
        try: os.close(fd)
        except: pass
        try: os.unlink(tp)
        except: pass
        return _(lang,'parse_failed')+f": {e}","text-danger",no_update,no_update
    os.unlink(tp)
    nm=Path(filename).stem
    return (html.Span([_(lang,'upload_ok')+": ",html.B(nm),f" ({len(st)} atoms)"]),"text-success",_structure_to_compact(st),
            {'name':nm,'n_atoms':len(st),'formula':str(st.composition.reduced_formula)})

# --- Render 3D viewer ---
@callback(
    Output('viewer-container','children'),Output('viewer-label','children'),Output('viewer-placeholder','style'),
    Input('current-structure','data'),Input('current-region','data'),Input('current-lang','data'),State('region-data','data'),
)
def render_structure(sd,cr,lang,rdj):
    l=lang or 'zh'
    hidden={'display':'none'}
    if sd is None:
        return ([],"",{'textAlign':'center','padding':'100px 20px','color':'#94a3b8'})
    st=_structure_from_compact(sd);ds=st;ck=f"full_{id(st)}";label=_(l,'view_full')
    if cr is not None and cr>=0 and rdj:
        try:
            rd=json.loads(rdj)
            if cr<len(rd) and rd[cr].get('indices'):
                ex=extract_region(st,rd[cr]['indices'])
                if ex: ds=ex;ck=f"region_{cr}_{id(ex)}";label=rd[cr].get('compound',f'region_{cr}')
        except: pass
    comp=_get_cached_viewer(ds,ck)
    return (comp.layout(),html.Small(label,className="text-muted"),hidden)

# --- Analysis ---
@callback(
    Output('analysis-results','style'),Output('result-name','children'),Output('result-classification','children'),
    Output('result-type','children'),Output('result-composition','children'),Output('result-sg','children'),
    Output('result-bonding','children'),Output('result-shape','children'),Output('result-description','children'),
    Output('result-features','children'),Output('region-full-card','children'),Output('region-list','children'),
    Output('region-combos','children'),Output('region-data','data'),Output('panel-mid-container','style'),
    Input('current-structure','data'),Input('current-lang','data'),State('session-name','data'),
)
def run_analysis(sd, lang, session):
    l=lang or 'zh';hidden={'display':'none'}
    if sd is None: return hidden,no_update,no_update,no_update,no_update,no_update,no_update,no_update,no_update,no_update,no_update,no_update,no_update,no_update,{'display':'none'}
    st=_structure_from_compact(sd)
    nm=session.get('name','unknown') if session else 'unknown'
    try: desc=understand(st,name=nm,lang=l);seg=segment_and_describe(st)
    except Exception as e:
        import traceback; traceback.print_exc()
        return ({'display':'block'},'',_(l,'parse_failed')+f": {e}",'','','','','','','','','','','',{'display':'none'})
    regions=seg.get('regions',[])
    if len(regions)>=2: clabel=_(l,'heterogeneous')
    elif desc.classification=='amorphous': clabel=_(l,'amorphous')
    else: clabel=_(l,'crystalline')
    bond_pairs=_all_bond_pairs(st)
    bdiv=html.Span([html.B(_(l,'bonding')+": "), *[html.Span(f"{p} {_(l,bt)}",className="bond-row") for p,bt in bond_pairs]])
    sg_str='-'
    if desc.spacegroup_symbol:
        sg_str=f"{desc.spacegroup_symbol} (#{desc.spacegroup_number})"
        if desc.crystal_system: sg_str+=f" · {desc.crystal_system}"
    comp_str=f"{desc.composition} · {desc.n_atoms} {_(l,'atoms_unit')}"
    fdiv=[html.Span(f,className="feature-tag") for f in (desc.key_features or [])] if desc.key_features else html.Span("-",className="text-muted small")
    full_card,region_list,combo_list,region_data=[],[],[],[]
    if len(regions)>=2:
        ta=sum(r.get('n_atoms',0) for r in regions)
        full_card.append(html.Div([
            html.Div(className="d-flex align-items-center mb-1",children=[
                html.Span(className="region-dot",style={'backgroundColor':'#64748b'}),
                html.Span(_(l,'view_full'),className="region-name"),
                html.Span(_(l,'current_label'),id={'type':'region-status','index':-1},style={'fontSize':'0.7rem','color':'#94a3b8','marginLeft':'auto'}),
            ]),
            html.Div(f"{ta} {_(l,'atoms_unit')} · {_(l,'view_full')}",style={'fontSize':'0.8rem','color':'#64748b'}),
            html.Div(className="text-end mt-1",children=[html.Button(_(l,'download_cif'),id={'type':'btn-dl-region','index':-1},className="btn btn-sm btn-outline-secondary",style={'fontSize':'0.7rem','padding':'1px 8px'})]),
        ],className="region-card",id={'type':'region-card','index':-1},n_clicks=0))
        for i,r in enumerate(regions):
            color=REGION_COLORS[i%len(REGION_COLORS)]
            ci=sorted(r.get('composition',{}).items())
            csr=', '.join(f"{el}:{cnt}" for el,cnt in ci) if ci else '?'
            region_list.append(html.Div([
                html.Div(className="d-flex align-items-center mb-1",children=[
                    html.Span(className="region-dot",style={'backgroundColor':color}),
                    html.Span(r.get('compound',f'Region {i+1}'),className="region-name"),
                    html.Span(_(l,'click_view'),id={'type':'region-status','index':i},style={'fontSize':'0.7rem','color':'#94a3b8','marginLeft':'auto'}),
                ]),
                html.Div(f"{r.get('n_atoms',0)} {_(l,'atoms_unit')} · {csr} · {r.get('shape','?')} · {r.get('crystallinity','?')} · CN={r.get('cn_mean',0):.1f}",style={'fontSize':'0.8rem','color':'#64748b'}),
                html.Div(className="text-end mt-1",children=[html.Button(_(l,'download_cif'),id={'type':'btn-dl-region','index':i},className="btn btn-sm btn-outline-secondary",style={'fontSize':'0.7rem','padding':'1px 8px'})]),
            ],className="region-card",id={'type':'region-card','index':i},n_clicks=0))
            region_data.append({'compound':r.get('compound',f'Region {i+1}'),'indices':r.get('indices',[]),'n_atoms':r.get('n_atoms',0)})
        for i in range(len(regions)):
            for j in range(i+1,len(regions)):
                ri,rj=regions[i],regions[j]
                ci=np.array([st[k].coords for k in ri['indices'][:50]])
                cj=np.array([st[k].coords for k in rj['indices'][:50]])
                if cdist(ci,cj).min()<4.0:
                    cname=f"{ri['compound']}+{rj['compound']}"
                    cidx=ri['indices']+rj['indices'];cn=len(cidx)
                    combo_idx = len(region_data)  # match region_data position
                    combo_list.append(html.Div([
                        html.Div(className="d-flex align-items-center mb-1",children=[
                            html.Span(className="region-dot",style={'backgroundColor':REGION_COLORS[i%len(REGION_COLORS)]}),
                            html.Span(className="region-dot",style={'backgroundColor':REGION_COLORS[j%len(REGION_COLORS)],'marginLeft':'-6px'}),
                            html.Span(cname,className="region-name"),
                            html.Span(_(l,'click_view'),id={'type':'region-status','index':combo_idx},style={'fontSize':'0.7rem','color':'#94a3b8','marginLeft':'auto'}),
                        ]),
                        html.Div(f"{cn} {_(l,'atoms_unit')} · {_(l,'combo_struct')}",style={'fontSize':'0.8rem','color':'#64748b'}),
                        html.Div(className="text-end mt-1",children=[html.Button(_(l,'download_cif'),id={'type':'btn-dl-region','index':combo_idx},className="btn btn-sm btn-outline-secondary",style={'fontSize':'0.7rem','padding':'1px 8px'})]),
                    ],className="region-card",id={'type':'region-card','index':combo_idx},n_clicks=0))
                    region_data.append({'compound':cname,'indices':cidx,'n_atoms':cn})
    else:
        region_list=html.Span(_(l,'single_phase'),className="text-muted small")
    if not combo_list: combo_list=html.Span(_(l,'no_adjacent'),className="text-muted small")
    desc_parts=[desc.description or '']
    if len(regions)>=2:
        rp=[]
        for i,r in enumerate(regions):
            rp.append(f"[{_(l,'region_label')}{i+1}] {r.get('compound','?')}: {r.get('n_atoms',0)} {_(l,'atoms_unit')}, "+', '.join(f'{k}:{v}' for k,v in sorted(r.get('composition',{}).items()))+f", {r.get('crystallinity','?')}")
        desc_parts.append(_(l,'components_label')+"; ".join(rp))
    fd=" | ".join(desc_parts)
    ms={'display':'block','width':'370px','flexShrink':'0','maxHeight':'calc(100vh - 40px)','overflowY':'auto','padding':'8px 12px','borderRight':'1px solid #e2e8f0'} if len(regions)>=2 else {'display':'none'}
    return ({'display':'block'},html.Span([html.B(_(l,'name_label')+": "),f" {desc.name}"]),
            html.Span([html.B(_(l,'classification_label')+": "),f" {clabel}"]),
            html.Span([html.B(_(l,'type_label')+": "),f" {desc.structure_type}"]),
            html.Span([html.B(_(l,'composition_label')+": "),f" {comp_str}"]),
            html.Span([html.B(_(l,'space_group')+": "),f" {sg_str}"]),bdiv,
            html.Span([html.B(_(l,'shape')+": "),f" {desc.overall_shape}"]),fd,fdiv,
            full_card,region_list,combo_list,json.dumps(region_data),ms)

# --- Region switching ---
@callback(Output('current-region','data'),Input({'type':'region-card','index':ALL},'n_clicks'),prevent_initial_call=True)
def switch_region(rcs):
    ctx=dash.callback_context
    if not ctx.triggered: return no_update
    try: return json.loads(ctx.triggered[0]['prop_id'].split('.')[0])['index']
    except: return no_update

@callback(
    Output({'type':'region-status','index':ALL},'children'),
    Input('current-region','data'),Input('current-lang','data'),State({'type':'region-status','index':ALL},'id'),
)
def update_region_status(cr,lang,sids):
    l=lang or 'zh'
    if not sids: return no_update
    return [_(l,'current_label') if s['index']==cr else _(l,'click_view') for s in sids]

@callback(
    Output({'type':'region-card','index':ALL},'className'),
    Input('current-region','data'),State({'type':'region-card','index':ALL},'id'),
)
def highlight_active(cr,cids):
    if not cids: return no_update
    return ["region-card active" if c['index']==cr else "region-card" for c in cids]

# --- Download ---
@callback(
    Output('download-cif', 'data'),
    Input({'type':'btn-dl-region','index':ALL},'n_clicks'),
    State('current-structure','data'),State('region-data','data'),
    prevent_initial_call=True,
)
def download_region(rcs, sd, rdj):
    ctx = dash.callback_context
    if not ctx.triggered or sd is None:
        return no_update

    # When DOM changes (new buttons appear), ALL callbacks fire even without clicks.
    # Detect real clicks: at least one n_clicks must be > 0.
    if not rcs or all(v is None or v == 0 for v in rcs):
        return no_update

    # Find which button was actually clicked
    try:
        trig = ctx.triggered[0]
        trig_id = json.loads(trig['prop_id'].split('.')[0])
        idx = trig_id['index']
        if idx >= len(rcs) or rcs[idx] is None or rcs[idx] == 0:
            return no_update
    except Exception:
        return no_update

    st = _structure_from_compact(sd)
    try:
        if idx == -1:
            cs = region_to_cif_string(st, name=st.composition.reduced_formula)
            return dcc.send_string(cs, filename=f"{st.composition.reduced_formula}_full.cif")
        rd = json.loads(rdj or '[]')
        if idx < len(rd) and rd[idx].get('indices'):
            ex = extract_region(st, rd[idx]['indices'])
            if ex:
                cs = region_to_cif_string(ex, name=rd[idx]['compound'])
                return dcc.send_string(cs, filename=f"{rd[idx]['compound']}.cif")
    except:
        pass
    return no_update

# --- Generate ---
@callback(
    Output('gen-status','children'),Output('gen-results','style'),Output('gen-result-data','data'),
    Output('current-structure','data',allow_duplicate=True),Output('session-name','data',allow_duplicate=True),
    Input('btn-generate','n_clicks'),State('gen-input','value'),State('current-lang','data'),
    prevent_initial_call=True,
)
def generate_structure(n,text,lang):
    l=lang or 'zh'
    if not text or not text.strip(): return _(l,'input_required'),no_update,no_update,no_update,no_update

    text = text.strip()

    # ---- JSON path: use assembly engine ----
    if text.startswith('{'):
        try:
            import json
            data = json.loads(text)
            spec = parse_json_spec(data)
            st = assemble_from_spec(spec)
        except json.JSONDecodeError as e:
            return html.Span(f"JSON parse error: {e}",style={'color':'#ef4444'}),no_update,no_update,no_update,no_update
        except Exception as e:
            import traceback;traceback.print_exc()
            return html.Span(_(l,'gen_failed')+f": {e}",style={'color':'#ef4444'}),no_update,no_update,no_update,no_update

        nm = spec.name
        try:
            ls = f"a={st.lattice.a:.2f} b={st.lattice.b:.2f} c={st.lattice.c:.2f}"
        except:
            ls = "-"
        gen_data = {'name':nm,'n_atoms':len(st),'lattice':ls,'formula':str(st.composition.reduced_formula),'desc':spec.description or nm}
        return (html.Span(_(l,'gen_success_fmt',desc=spec.description or nm),style={'color':'#22c55e'}),{'display':'block'},
                gen_data,
                _structure_to_compact(st),{'name':nm,'n_atoms':len(st),'formula':str(st.composition.reduced_formula)})

    # ---- NL path: use existing parser ----
    try: parsed=parse_natural_language(text)
    except Exception as e: return _(l,'parse_failed')+f": {e}",no_update,no_update,no_update,no_update
    if parsed.spec_type=='unknown': return html.Span([_(l,'no_parse')+": ",parsed.description],style={'color':'#ef4444'}),no_update,no_update,no_update,no_update
    try:
        sd=parsed.specs[0] if parsed.specs else None
        if not sd: return _(l,'gen_no_spec'),no_update,no_update,no_update,no_update
        stype=sd.get('type',parsed.spec_type);ss=sd.get('spec',{})
        if stype=='crystal':
            spec=CrystalSpec(composition=ss.get('composition','Si'),prototype=ss.get('prototype'),supercell=tuple(ss.get('supercell',[1,1,1])))
            st=generate_crystal(spec)
        elif stype=='amorphous': st=generate_amorphous(AmorphousSpec(composition=ss.get('composition','SiO2')),library=get_library())
        elif stype=='heterojunction':
            ms=[]
            for m in sd.get('materials',[]):
                mt=m['type']
                if mt=='crystal': ms.append(CrystalSpec(composition=m['spec']['composition']))
                elif mt=='amorphous': ms.append(AmorphousSpec(composition=m['spec']['composition']))
                elif mt=='sheet': ms.append(SheetSpec(composition=m['spec']['composition']))
            r=generate_heterojunction(HeterojunctionSpec(materials=ms,gap=2.0,vacuum=15.0));st=r['structure']
        elif stype=='nanostructure':
            cd=sd.get('core',{})
            spec=NanostructureSpec(core=CrystalSpec(composition=cd.get('composition','Si')),shape=sd.get('shape','sphere'),dimensions=sd.get('dimensions',{}))
            r=generate_nanostructure(spec);st=r['structure']
        elif stype=='sheet':
            spec=SheetSpec(composition=ss.get('composition','C'),prototype=ss.get('prototype'));r=generate_sheet(spec);st=r['structure']
        else: return _(l,'gen_unsupported').format(t=stype),no_update,no_update,no_update,no_update
    except Exception as e:
        import traceback;traceback.print_exc()
        return html.Span(_(l,'gen_failed')+f": {e}",style={'color':'#ef4444'}),no_update,no_update,no_update,no_update
    nm=f"generated-{st.composition.reduced_formula}"
    lat=st.lattice;ls=f"a={lat.a:.2f} b={lat.b:.2f} c={lat.c:.2f}"
    gen_data={'name':nm,'n_atoms':len(st),'lattice':ls,'formula':str(st.composition.reduced_formula),'desc':parsed.description}
    return (html.Span([_(l,'gen_success_fmt',desc=parsed.description)],style={'color':'#22c55e'}),{'display':'block'},
            gen_data,
            _structure_to_compact(st),{'name':nm,'n_atoms':len(st),'formula':str(st.composition.reduced_formula)})

# --- Render generation results (responds to language change) ---
@callback(
    Output('gen-result-name','children'),Output('gen-result-natoms','children'),
    Output('gen-result-lattice','children'),Output('gen-result-description','children'),
    Input('gen-result-data','data'),Input('current-lang','data'),
)
def render_gen_results(data,lang):
    l=lang or 'zh'
    if not data:
        return '','','',''
    return (html.Span([html.B(_(l,'gen_name')+": "),f" {data.get('name','-')}"]),
            html.Span([html.B(_(l,'gen_natoms')+": "),f" {data.get('n_atoms','-')}"]),
            html.Span([html.B(_(l,'gen_cell')+": "),f" {data.get('lattice','-')}"]),
            html.Span([html.B(_(l,'gen_comp')+": "),f" {data.get('formula','-')}"]))

@callback(
    Output('gen-status','children',allow_duplicate=True),
    Input('btn-preview','n_clicks'),
    State('gen-input','value'),
    State('current-lang','data'),
    prevent_initial_call=True,
)

def preview_parse(n, text, lang):
    l=lang or "zh"
    if not text or not text.strip(): return _(l,"input_required")
    try:
        p=parse_natural_language(text.strip())
        return html.Span(_(l,"parse_preview_fmt",spec=p.spec_type,desc=p.description,conf=p.confidence))
    except Exception as e: return _(l,"parse_failed")+f": {e}"

if __name__=="__main__":
    import warnings;warnings.filterwarnings("ignore")
    print("="*50);print("Crystal Toolkit Viewer");print("http://localhost:8050");print("="*50)
    get_library();ctc.register_crystal_toolkit(app=app,layout=app.layout);app.run(debug=True,port=8050)
