/**
 * i18n.js - Client-side internationalization module.
 *
 * Provides translation dictionaries for Chinese/English,
 * a language toggle, and a t() helper for looking up keys.
 */

const TRANSLATIONS = {
  zh: {
    // Nav
    tab_analyze: '解析结构',
    tab_generate: '生成结构',
    // Upload
    upload_label: '上传结构文件',
    upload_hint: '拖放 CIF 文件到此处，或点击选择',
    upload_formats: '支持 .cif .poscar .vasp 格式',
    upload_ok: '已上传',
    upload_fail: '上传失败',
    // Analysis results
    basic_info: '基本信息',
    name_label: '结构名称',
    classification_label: '分类',
    type_label: '结构类型',
    composition_label: '化学式 / 原子数',
    space_group: '空间群',
    crystal_system: '晶系',
    bonding_label: '成键类型',
    shape_label: '整体形状',
    description_label: '描述',
    key_features: '关键特征',
    structure_split: '结构拆分',
    region_count: '个区域',
    view_all: '全部',
    download_all: '下载全部',
    download_cif: '下载完整结构 CIF',
    // Viewer controls
    ball_stick: '球棍模型',
    spacefill: '空间填充',
    licorice: '线框',
    unitcell: '晶胞',
    autorotate: '自动旋转',
    reset_view: '重置视角',
    viewer_hint: '拖拽旋转 · 滚轮缩放 · 右键平移',
    analyzing: '分析中...',
    // Generate
    nl_input: '自然语言输入',
    gen_placeholder: '输入自然语言描述，例如：\n· Si\n· 生成一个SiO2非晶结构\n· Si/SiO2 异质结\n· TiN/HfO2 界面\n· Si 纳米颗粒 半径8\n· Si 纳米线 半径5 高度20\n· BaTiO3 3x3x3超胞',
    btn_generate: '生成结构',
    btn_preview: '预览解析',
    quick_examples: '快速示例',
    gen_results: '生成结果',
    gen_name: '名称',
    gen_natoms: '原子数',
    gen_cell: '晶胞参数',
    gen_analysis: '分析结果',
    generating: '生成中...',
    // Classification
    bulk_crystal: '体相晶体',
    amorphous: '非晶态',
    surface_slab: '表面/板',
    composite: '复合',
    // Bonding
    metallic: '金属键',
    covalent: '共价键',
    polar_covalent: '极性共价键',
    ionic: '离子键',
    mixed: '混合键',
    // Library status
    library_status: '结构库',
    library_init: '初始化中...',
    library_structures: '个结构',
    // Misc
    atoms: '个原子',
  },
  en: {
    // Nav
    tab_analyze: 'Analyze',
    tab_generate: 'Generate',
    // Upload
    upload_label: 'Upload Structure File',
    upload_hint: 'Drop CIF file here, or click to select',
    upload_formats: 'Supports .cif .poscar .vasp formats',
    upload_ok: 'Uploaded',
    upload_fail: 'Upload failed',
    // Analysis results
    basic_info: 'Basic Info',
    name_label: 'Structure Name',
    classification_label: 'Classification',
    type_label: 'Structure Type',
    composition_label: 'Formula / Atoms',
    space_group: 'Space Group',
    crystal_system: 'Crystal System',
    bonding_label: 'Bonding Type',
    shape_label: 'Overall Shape',
    description_label: 'Description',
    key_features: 'Key Features',
    structure_split: 'Region Split',
    region_count: 'regions',
    view_all: 'All',
    download_all: 'Download All',
    download_cif: 'Download Full CIF',
    // Viewer controls
    ball_stick: 'Ball & Stick',
    spacefill: 'Space Fill',
    licorice: 'Wireframe',
    unitcell: 'Unit Cell',
    autorotate: 'Auto Rotate',
    reset_view: 'Reset View',
    viewer_hint: 'Drag to rotate · Scroll to zoom · Right-drag to pan',
    analyzing: 'Analyzing...',
    // Generate
    nl_input: 'Natural Language Input',
    gen_placeholder: 'Enter description, e.g.:\n· Si\n· Generate amorphous SiO2\n· Si/SiO2 heterojunction\n· TiN/HfO2 interface\n· Si nanoparticle radius 8\n· Si nanowire radius 5 height 20\n· BaTiO3 3x3x3 supercell',
    btn_generate: 'Generate',
    btn_preview: 'Preview Parse',
    quick_examples: 'Quick Examples',
    gen_results: 'Result',
    gen_name: 'Name',
    gen_natoms: 'Atoms',
    gen_cell: 'Cell Parameters',
    gen_analysis: 'Analysis',
    generating: 'Generating...',
    // Classification
    bulk_crystal: 'Bulk Crystal',
    amorphous: 'Amorphous',
    surface_slab: 'Surface/Slab',
    composite: 'Composite',
    // Bonding
    metallic: 'Metallic',
    covalent: 'Covalent',
    polar_covalent: 'Polar Covalent',
    ionic: 'Ionic',
    mixed: 'Mixed',
    // Library status
    library_status: 'Library',
    library_init: 'Initializing...',
    library_structures: 'structures',
    // Misc
    atoms: 'atoms',
  },
};

// Current language, persisted in sessionStorage
let _currentLang = sessionStorage.getItem('lang') || 'zh';

/**
 * Get translation for a key in the current language.
 * Falls back to Chinese if key not found in current language.
 */
function t(key) {
  const lang = _currentLang;
  return (TRANSLATIONS[lang] && TRANSLATIONS[lang][key])
    || (TRANSLATIONS.zh && TRANSLATIONS.zh[key])
    || key;
}

/**
 * Get current language code.
 */
function getLang() {
  return _currentLang;
}

/**
 * Toggle language between 'zh' and 'en'.
 * Persists choice in sessionStorage.
 */
function toggleLang() {
  _currentLang = _currentLang === 'zh' ? 'en' : 'zh';
  sessionStorage.setItem('lang', _currentLang);
  return _currentLang;
}

/**
 * Update all elements with data-i18n attributes.
 * data-i18n="key" → sets textContent
 * data-i18n-placeholder="key" → sets placeholder
 * data-i18n-title="key" → sets title
 */
function applyTranslations() {
  const lang = _currentLang;
  document.documentElement.lang = lang === 'zh' ? 'zh-CN' : 'en';

  // Text content
  document.querySelectorAll('[data-i18n]').forEach(el => {
    const key = el.getAttribute('data-i18n');
    const val = t(key);
    if (val !== key) el.textContent = val;
  });

  // Placeholders
  document.querySelectorAll('[data-i18n-placeholder]').forEach(el => {
    const key = el.getAttribute('data-i18n-placeholder');
    const val = t(key);
    if (val !== key) el.placeholder = val;
  });

  // Titles
  document.querySelectorAll('[data-i18n-title]').forEach(el => {
    const key = el.getAttribute('data-i18n-title');
    const val = t(key);
    if (val !== key) el.title = val;
  });

  // Update lang toggle button
  const langBtn = document.getElementById('lang-toggle-btn');
  if (langBtn) {
    langBtn.textContent = lang === 'zh' ? 'EN' : '中文';
  }

  // Notify other modules
  window.dispatchEvent(new CustomEvent('lang-changed', { detail: { lang } }));
}

export { t, getLang, toggleLang, applyTranslations, TRANSLATIONS };
