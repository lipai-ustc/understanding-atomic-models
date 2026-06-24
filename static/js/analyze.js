import { createViewer } from './viewer.js';
import { t, getLang } from './i18n.js';

const AnalyzePage = {
    viewer: null,
    sessionId: null,
    structureData: null,
    currentPdb: null,
    currentColors: null,
    currentRegionLabels: null,
    latticeData: null,
    regions: [],
    colors: [],
    regionLabels: [],
    viewingSingleRegion: -1,

    async init() {
        this.setupUpload();
        this.setupDragDrop();
        this.viewer = await createViewer('viewport-analyze');

        // Listen for language changes to re-render dynamic content
        window.addEventListener('lang-changed', () => {
            this.refreshDisplay();
        });
    },

    async _ensureViewer() {
        if (this.viewer && this.viewer.initialized) return;
        while (!this.viewer || !this.viewer.initialized) { await new Promise(r => setTimeout(r, 200)); }
    },

    setupUpload() {
        const fi = document.getElementById('file-input');
        if (!fi) return;
        fi.addEventListener('change', (e) => { if (e.target.files.length > 0) this.uploadFile(e.target.files[0]); });
    },

    setupDragDrop() {
        const zone = document.getElementById('upload-zone');
        if (!zone) return;
        zone.addEventListener('dragover', (e) => { e.preventDefault(); zone.classList.add('dragover'); });
        zone.addEventListener('dragleave', () => { zone.classList.remove('dragover'); });
        zone.addEventListener('drop', (e) => {
            e.preventDefault(); e.stopPropagation(); zone.classList.remove('dragover');
            const files = e.dataTransfer && e.dataTransfer.files;
            if (files && files.length > 0) this.uploadFile(files[0]);
        });
    },

    async uploadFile(file) {
        const status = document.getElementById('upload-status');
        status.innerHTML = '<span class="spinner"></span> Uploading: ' + file.name;
        const fd = new FormData(); fd.append('file', file);
        try {
            const res = await fetch('/api/upload', { method: 'POST', body: fd });
            const data = await res.json();
            if (!res.ok) throw new Error(data.error || 'Upload failed');
            this.sessionId = data.session_id;
            this.structureData = data.structure;
            this.currentPdb = data.pdb;
            this.latticeData = (data.structure && data.structure.lattice) || null;
            status.innerHTML = '<span style="color:#22c55e;">OK</span> ' + data.name + ' (' + data.n_atoms + ' atoms)';
            await this._ensureViewer();
            try {
                if (this.viewer && this.viewer.initialized) {
                    await this.viewer.loadStructure(data.pdb, [], [], this.latticeData);
                }
            } catch (e) { console.warn('Viewer:', e); }
            await this.analyze();
        } catch (e) {
            status.innerHTML = '<span style="color:#ef4444;">FAIL</span> ' + (e.message || e);
            App.showToast(e.message || 'Error', 'error');
        }
    },

    async analyze() {
        if (!this.sessionId) return;
        const loading = document.getElementById('loading-analyze');
        loading.classList.remove('hidden');
        try {
            const res = await fetch('/api/analyze', { method: 'POST', headers: {'Content-Type':'application/json'}, body: JSON.stringify({session_id: this.sessionId}) });
            const data = await res.json();
            if (!res.ok) throw new Error(data.error || 'Analysis failed');
            this.displayResults(data.description, data.segmentation, data.colors, data.pdb);
            if (data.pdb && data.segmentation && data.segmentation.regions.length > 1) {
                const labels = data.segmentation.regions.map((r,i) => String.fromCharCode(65+i));
                this.colors = data.colors;
                this.regionLabels = labels;
                this.currentColors = data.colors;
                this.currentRegionLabels = labels;
                this.currentPdb = data.pdb;
                await this.viewer.loadStructure(data.pdb, data.colors, labels, this.latticeData);
            }
            this.viewingSingleRegion = -1;
        } catch (e) {
            App.showToast('Analysis: ' + (e.message||e), 'error');
        } finally { loading.classList.add('hidden'); }
    },

    /**
     * Refresh display text when language changes (without re-analyzing).
     */
    refreshDisplay() {
        if (!this.lastDesc) return;
        this.displayResults(this.lastDesc, this.lastSeg, this.lastColors, this.currentPdb);
    },

    displayResults(desc, seg, colors, pdb) {
        // Cache for language refresh
        this.lastDesc = desc;
        this.lastSeg = seg;
        this.lastColors = colors;

        document.getElementById('analyze-results').style.display = 'block';
        document.getElementById('res-name').textContent = desc.name || '-';
        document.getElementById('res-classification').textContent = this.fmtClass(desc.classification);
        document.getElementById('res-structure-type').textContent = desc.structure_type || '-';
        document.getElementById('res-composition').textContent = (desc.composition||'') + ' / ' + (desc.n_atoms||0) + ' ' + t('atoms');
        var sg = '-';
        if (desc.spacegroup_symbol) { sg = desc.spacegroup_symbol; if (desc.spacegroup_number) sg += ' (#' + desc.spacegroup_number + ')'; }
        document.getElementById('res-spacegroup').textContent = sg;
        document.getElementById('res-crystal-system').textContent = desc.crystal_system || '-';
        document.getElementById('res-bonding').textContent = this.fmtBond(desc.bonding_type);
        document.getElementById('res-shape').textContent = desc.overall_shape || '-';
        document.getElementById('res-description').textContent = desc.description || '-';
        var fs = document.getElementById('features-section'), fd = document.getElementById('res-features');
        if (desc.key_features && desc.key_features.length) { fs.style.display='block'; fd.innerHTML = desc.key_features.map(function(f){return '<span class="feature-tag">'+esc(f)+'</span>';}).join(''); }
        else { fs.style.display='none'; }
        var rs = document.getElementById('regions-section'), rl = document.getElementById('region-list');
        if (seg.regions && seg.regions.length) {
            rs.style.display='block'; document.getElementById('n-regions').textContent = seg.regions.length;
            this.regions = seg.regions; this.colors = colors || [];
            rl.innerHTML = seg.regions.map(function(r,i){
                var c = colors[i]||'#fff', lb = String.fromCharCode(65+i);
                var cs = Object.entries(r.composition||{}).map(function(p){return p[0]+':'+p[1];}).join(', ');
                return '<div class="region-card" data-index="'+i+'"><div class="region-card-header"><div class="region-color-dot" style="background:'+c+';"></div><div class="region-name">'+esc(r.compound)+'</div></div><div class="region-card-body"><div class="region-stats">'+r.n_atoms+' '+t('atoms')+' &middot; '+esc(cs)+'</div><div class="region-meta"><span>'+esc(r.crystallinity||'')+'</span><span>Shape: '+esc(r.shape||'')+'</span><span>CN='+(r.cn_mean||0).toFixed(1)+' &plusmn;'+(r.cn_std||0).toFixed(2)+'</span></div></div><div class="region-card-actions"><button class="btn btn-secondary btn-xs" onclick="AnalyzePage.viewRegion('+i+')">View</button><button class="btn btn-secondary btn-xs" onclick="AnalyzePage.downloadRegion('+i+')">CIF</button></div></div>';
            }).join('');
        } else { rs.style.display='none'; }
    },

    async viewRegion(idx) {
        if (!this.sessionId) return;
        try {
            var res = await fetch('/api/view-region', { method:'POST', headers:{'Content-Type':'application/json'}, body: JSON.stringify({session_id:this.sessionId, region_index:idx}) });
            var data = await res.json();
            if (!res.ok) throw new Error(data.error);
            await this.viewer.loadStructure(data.pdb, [], [], this.latticeData);
            this.viewingSingleRegion = idx;
            App.showToast('Region: '+data.compound, 'success');
        } catch(e) { App.showToast('View failed: '+(e.message||e), 'error'); }
    },

    async viewFullStructure() {
        if (!this.sessionId || !this.currentPdb) return;
        if (this.currentColors && this.currentRegionLabels && this.regions.length>1) {
            await this.viewer.loadStructure(this.currentPdb, this.currentColors, this.currentRegionLabels, this.latticeData);
        } else {
            await this.viewer.loadStructure(this.currentPdb, [], [], this.latticeData);
        }
        this.viewingSingleRegion = -1;
        App.showToast('Full structure', 'success');
    },

    async downloadRegion(idx) {
        if (!this.sessionId) return;
        try {
            var res = await fetch('/api/download-region', { method:'POST', headers:{'Content-Type':'application/json'}, body: JSON.stringify({session_id:this.sessionId, region_index:idx}) });
            var data = await res.json();
            if (!res.ok) throw new Error(data.error);
            var blob = new Blob([data.cif], {type:'text/plain'});
            var a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = data.compound+'_region.cif'; a.click();
            App.showToast('Downloaded: '+data.compound, 'success');
        } catch(e) { App.showToast('Download failed: '+(e.message||e), 'error'); }
    },

    async downloadAllRegions() {
        if (!this.sessionId) return;
        try {
            var res = await fetch('/api/download-all-regions', { method:'POST', headers:{'Content-Type':'application/json'}, body: JSON.stringify({session_id:this.sessionId}) });
            var data = await res.json();
            if (!res.ok) throw new Error(data.error);
            for (var r of data.regions) {
                var blob = new Blob([r.cif], {type:'text/plain'});
                var a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = r.compound+'_region.cif'; a.click();
            }
            App.showToast('Downloaded '+data.total+' regions', 'success');
        } catch(e) { App.showToast('Failed: '+(e.message||e), 'error'); }
    },

    setRepresentation(type) {
        document.querySelectorAll('#page-analyze .viewer-btn').forEach(function(b){b.classList.remove('active');});
        var btn = document.getElementById('btn-'+type.replace('+','-'));
        if (btn) btn.classList.add('active');
        this.viewer.setRepresentation(type);
    },
    toggleUnitCell() { document.getElementById('btn-unitcell').classList.toggle('active'); this.viewer.toggleUnitCell(); },
    toggleAutoRotate() { document.getElementById('btn-autorotate').classList.toggle('active'); this.viewer.toggleAutoRotate(); },
    resetView() { this.viewer.resetView(); },

    downloadCIF() {
        if (!this.currentPdb) { App.showToast('No structure', 'info'); return; }
        var blob = new Blob([this.currentPdb], {type:'text/plain'});
        var a = document.createElement('a'); a.href = URL.createObjectURL(blob);
        a.download = ((this.structureData && this.structureData.formula) || 'structure') + '_full.pdb'; a.click();
    },

    fmtClass(c) {
        var m = {
            bulk_crystal: t('bulk_crystal'),
            amorphous: t('amorphous'),
            surface_or_slab: t('surface_slab'),
            composite: t('composite'),
        };
        return m[c]||c||'-';
    },
    fmtBond(b) {
        var m = {
            metallic: t('metallic'),
            covalent: t('covalent'),
            polar_covalent: t('polar_covalent'),
            ionic: t('ionic'),
            mixed: t('mixed'),
        };
        return m[b]||b||'-';
    },
};

function esc(s) { if (!s) return ''; var d=document.createElement('div'); d.textContent=s; return d.innerHTML; }
window.AnalyzePage = AnalyzePage;
