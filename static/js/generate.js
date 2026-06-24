import { createViewer } from './viewer.js';
import { t, getLang } from './i18n.js';

const GeneratePage = {
    viewer: null,
    sessionId: null,
    structureData: null,
    currentPdb: null,
    currentColors: null,
    currentRegionLabels: null,
    latticeData: null,
    colors: [],
    regionLabels: [],
    viewingSingleRegion: -1,

    async init() {
        this.viewer = await createViewer('viewport-generate');
        document.getElementById('btn-generate').addEventListener('click', () => this.generate());
        this.loadExamples();

        // Listen for language changes to re-render dynamic content
        window.addEventListener('lang-changed', () => {
            this.refreshDisplay();
        });
    },

    async generate() {
        var text = document.getElementById('gen-input').value.trim();
        if (!text) { App.showToast(t('input_required') || 'Enter a description', 'info'); return; }
        var loading = document.getElementById('loading-generate');
        loading.classList.remove('hidden');
        try {
            var res = await fetch('/api/generate', { method:'POST', headers:{'Content-Type':'application/json'}, body: JSON.stringify({text:text}) });
            var data = await res.json();
            if (!res.ok) {
                if (data.parsed) { document.getElementById('parse-preview').innerHTML = '<div style="color:#f59e0b;font-size:0.8rem;">Parsed: '+esc(data.parsed.description)+' (confidence: '+data.parsed.confidence+')</div>'; }
                throw new Error(data.error || 'Generation failed');
            }
            this.sessionId = data.session_id;
            this.structureData = data.structure;
            this.currentPdb = data.pdb;
            this.latticeData = (data.structure && data.structure.lattice) || null;
            this.displayResults(data);
            if (data.segmentation && data.segmentation.regions.length > 1) {
                var labels = data.segmentation.regions.map(function(r,i){ return String.fromCharCode(65+i); });
                this.colors = data.colors; this.regionLabels = labels;
                this.currentColors = data.colors; this.currentRegionLabels = labels;
                await this.viewer.loadStructure(data.pdb, data.colors, labels, this.latticeData);
            } else {
                this.colors = []; this.regionLabels = [];
                await this.viewer.loadStructure(data.pdb, [], [], this.latticeData);
            }
            this.viewingSingleRegion = -1;
        } catch (e) {
            App.showToast('Generate: '+(e.message||e), 'error');
        } finally { loading.classList.add('hidden'); }
    },

    async previewParse() {
        var text = document.getElementById('gen-input').value.trim();
        if (!text) return;
        var res = await fetch('/api/generate/parse-nl', { method:'POST', headers:{'Content-Type':'application/json'}, body: JSON.stringify({text:text}) });
        var data = await res.json();
        var el = document.getElementById('parse-preview');
        if (data.spec_type === 'unknown') { el.innerHTML = '<div style="color:#ef4444;font-size:0.8rem;">'+esc(data.description)+'</div>'; }
        else { el.innerHTML = '<div style="color:#22c55e;font-size:0.8rem;">Type: '+esc(data.spec_type)+' | '+esc(data.description)+' (conf: '+data.confidence+')</div>'; }
    },

    async loadExamples() {
        try {
            var res = await fetch('/api/examples');
            var examples = await res.json();
            var el = document.getElementById('gen-examples');
            el.innerHTML = examples.map(function(e){ return '<span class="chip" onclick="document.getElementById(\'gen-input\').value=\''+esc(e.text)+'\';GeneratePage.generate();">'+esc(e.name)+'</span>'; }).join('');
        } catch(e) {}
    },

    /**
     * Refresh display text when language changes (without re-generating).
     */
    refreshDisplay() {
        if (!this.lastGenData) return;
        this.displayResults(this.lastGenData);
    },

    displayResults(data) {
        // Cache for language refresh
        this.lastGenData = data;

        var desc = data.description || {};
        var resPanel = document.getElementById('generate-results');
        resPanel.style.display = 'block';
        document.getElementById('gen-res-name').textContent = data.name || '-';
        document.getElementById('gen-res-natoms').textContent = data.structure ? data.structure.n_atoms : '-';
        var lat = data.structure && data.structure.lattice;
        document.getElementById('gen-res-lattice').textContent = lat ? 'a='+lat.a.toFixed(2)+' b='+lat.b.toFixed(2)+' c='+lat.c.toFixed(2)+' α='+lat.alpha.toFixed(1)+'° β='+lat.beta.toFixed(1)+'° γ='+lat.gamma.toFixed(1)+'°' : '-';
        document.getElementById('gen-res-description').textContent = desc.description || '-';
        var seg = data.segmentation;
        var rs = document.getElementById('gen-regions-section'), rl = document.getElementById('gen-region-list');
        if (seg && seg.regions && seg.regions.length) {
            rs.style.display='block'; document.getElementById('gen-n-regions').textContent = seg.regions.length;
            var colors = data.colors || [];
            rl.innerHTML = seg.regions.map(function(r,i){
                var c = colors[i]||'#fff';
                var cs = Object.entries(r.composition||{}).map(function(p){return p[0]+':'+p[1];}).join(', ');
                return '<div class="region-card"><div class="region-card-header"><div class="region-color-dot" style="background:'+c+';"></div><div class="region-name">'+esc(r.compound)+'</div></div><div class="region-card-body"><div class="region-stats">'+r.n_atoms+' '+t('atoms')+' &middot; '+esc(cs)+'</div><div class="region-meta"><span>'+esc(r.crystallinity||'')+'</span><span>Shape: '+esc(r.shape||'')+'</span><span>CN='+(r.cn_mean||0).toFixed(1)+' &plusmn;'+(r.cn_std||0).toFixed(2)+'</span></div></div><div class="region-card-actions"><button class="btn btn-secondary btn-xs" onclick="GeneratePage.viewRegion('+i+')">View</button><button class="btn btn-secondary btn-xs" onclick="GeneratePage.downloadRegion('+i+')">CIF</button></div></div>';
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
        } catch(e) { App.showToast('View: '+(e.message||e), 'error'); }
    },

    async viewFullStructure() {
        if (!this.sessionId || !this.currentPdb) return;
        if (this.currentColors && this.currentRegionLabels && this.regionLabels.length>1) {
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
        } catch(e) { App.showToast('Download: '+(e.message||e), 'error'); }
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
        } catch(e) { App.showToast('Download: '+(e.message||e), 'error'); }
    },

    setRepresentation(type) {
        document.querySelectorAll('#page-generate .viewer-btn').forEach(function(b){b.classList.remove('active');});
        var btn = document.getElementById('gen-btn-'+type.replace('+','-'));
        if (btn) btn.classList.add('active');
        this.viewer.setRepresentation(type);
    },
    toggleUnitCell() { document.getElementById('gen-btn-unitcell').classList.toggle('active'); this.viewer.toggleUnitCell(); },
    toggleAutoRotate() { document.getElementById('gen-btn-autorotate').classList.toggle('active'); this.viewer.toggleAutoRotate(); },
    resetView() { this.viewer.resetView(); },

    downloadCIF() {
        if (!this.currentPdb) { App.showToast('No structure', 'info'); return; }
        var blob = new Blob([this.currentPdb], {type:'text/plain'});
        var a = document.createElement('a'); a.href = URL.createObjectURL(blob);
        a.download = ((this.structureData && this.structureData.formula) || 'structure') + '_full.pdb'; a.click();
    },
};

window.GeneratePage = GeneratePage;
function esc(s) { if (!s) return ""; var d=document.createElement("div"); d.textContent=s; return d.innerHTML; }
