/**
 * viewer.js - NGL Viewer wrapper tuned for crystal structures.
 *
 * Key rendering choices (Materials Project style):
 * - covalent radius: each element sized by its real atomic radius
 * - soft lighting with slight specular for depth
 * - orthographic camera (no perspective distortion)
 * - crisp white background
 */

const NGL_READY = new Promise((resolve) => {
    function check() {
        if (window.NGL && window.NGL.Stage) { resolve(window.NGL); }
        else { setTimeout(check, 50); }
    }
    check();
    setTimeout(() => { if (!window.NGL) { console.warn('NGL not loaded'); resolve(null); } }, 15000);
});

const REPR_PARAMS = {
    'ball+stick': {
        type: 'ball+stick',
        params: {
            aspectRatio: 1.8,
            radiusType: 'covalent',
            radiusScale: 0.45,
            bondRadius: 0.12,
            multipleBond: 'symmetric',
            colorScheme: 'element',
            colorScale: 'jmol',
            roughness: 0.4,
            metalness: 0.1,
            flatShaded: false,
        }
    },
    'spacefill': {
        type: 'spacefill',
        params: {
            radiusType: 'covalent',
            radiusScale: 1.0,
            colorScheme: 'element',
            colorScale: 'jmol',
            roughness: 0.35,
            metalness: 0.05,
            flatShaded: false,
        }
    },
    'licorice': {
        type: 'licorice',
        params: {
            radiusType: 'covalent',
            radiusScale: 0.2,
            bondRadius: 0.07,
            colorScheme: 'element',
            colorScale: 'jmol',
            roughness: 0.45,
            metalness: 0.1,
            flatShaded: false,
        }
    },
};

class StructureViewer {
    constructor(elementId) {
        this.elementId = elementId;
        this.stage = null;
        this.structureComp = null;
        this.currentRepr = 'ball+stick';
        this.regionVis = {};
        this.colors = [];
        this.regionLabels = [];
        this.pdb = null;
        this._latticeData = null;
        this._showCell = false;
        this._cellComp = null;
        this.ready = false;
        this._initPromise = null;
    }

    async init() {
        if (this._initPromise) return this._initPromise;
        this._initPromise = (async () => {
            const NGL = await NGL_READY;
            if (!NGL) return;
            const el = document.getElementById(this.elementId);
            if (!el) return;

            this.stage = new NGL.Stage(el, {
                backgroundColor: '#ffffff',
                quality: 'high',
                antialias: true,
                sampleLevel: 2,
                cameraType: 'orthographic',
            });

            this.stage.setParameters({
                clipNear: -200,
                clipFar: 300,
                clipDist: 0,
                fogNear: 10000,
                fogFar: 30000,
            });

            this.ready = true;
        })();
        return this._initPromise;
    }

    async loadStructure(pdb, colors, regionLabels, latticeData) {
        colors = colors || []; regionLabels = regionLabels || []; latticeData = latticeData || null;
        await this.init();
        if (!this.stage) return;
        this.clear();
        this.pdb = pdb;
        this.colors = colors;
        this.regionLabels = regionLabels;
        this._latticeData = latticeData;
        this.regionVis = {};
        for (const l of regionLabels) this.regionVis[l] = true;

        const blob = new Blob([pdb], { type: 'text/plain' });
        try {
            this.structureComp = await this.stage.loadFile(blob, {
                ext: 'pdb', asTrajectory: false, firstModelOnly: true,
            });
        } catch (e) { console.error(e); return; }

        this._rebuild();
        this._drawCell();
        setTimeout(() => this.autoFit(), 200);
    }

    _rebuild() {
        if (!this.structureComp) return;
        this.structureComp.removeAllRepresentations();
        const p = REPR_PARAMS[this.currentRepr] || REPR_PARAMS['ball+stick'];

        if (this.colors.length === 0 || this.regionLabels.length === 0) {
            this.structureComp.addRepresentation(p.type, p.params);
            return;
        }
        for (let i = 0; i < this.regionLabels.length; i++) {
            const lbl = this.regionLabels[i];
            if (!this.regionVis[lbl]) continue;
            const color = this.colors[i] || '#333';
            try {
                this.structureComp.addRepresentation(p.type, {
                    ...p.params, sele: ':' + lbl,
                    colorScheme: undefined, colorScale: undefined, color: color,
                });
            } catch (e) {
                try {
                    this.structureComp.addRepresentation(p.type, {
                        ...p.params,
                        colorScheme: undefined, colorScale: undefined, color: color,
                    });
                } catch (e2) {}
            }
        }
    }

    _drawCell() {
        if (!this._showCell || !this._latticeData || !this.stage) return;
        const d = this._latticeData;
        const r = Math.PI / 180;
        const ar = d.alpha * r, br = d.beta * r, gr = d.gamma * r;
        const v1 = [d.a, 0, 0];
        const v2 = [d.b * Math.cos(gr), d.b * Math.sin(gr), 0];
        const sg = Math.sin(gr);
        const cy = sg > 1e-3 ? (Math.cos(ar) - Math.cos(br) * Math.cos(gr)) / sg : 0;
        const cz = Math.sqrt(Math.max(0, 1 - Math.cos(br) ** 2 - cy * cy)) * d.c;
        const v3 = [d.c * Math.cos(br), d.c * cy, cz];
        const mx = v1[0] + v2[0] + v3[0];
        const my = v1[1] + v2[1] + v3[1];
        const mz = v1[2] + v2[2] + v3[2];

        if (this._cellComp) {
            try { this.stage.removeComponent(this._cellComp); } catch(e){}
        }
        try {
            this._cellComp = this.stage.addComponentFromObject({
                type: 'box', position1: [0,0,0], position2: [mx,my,mz],
                color: '#333333', opacity: 0.6, side: 'front', wireframe: true,
            });
        } catch(e){}
    }

    rep(type) { this.currentRepr = type; this._rebuild(); }
    show(lbl) { this.regionVis[lbl] = true; this._rebuild(); }
    hide(lbl) { this.regionVis[lbl] = false; this._rebuild(); }
    showAll() {
        for (const l of this.regionLabels) this.regionVis[l] = true;
        this._rebuild();
    }
    cell() {
        this._showCell = !this._showCell;
        if (this._showCell) this._drawCell();
        else if (this._cellComp && this.stage) {
            try { this.stage.removeComponent(this._cellComp); } catch(e){}
            this._cellComp = null;
        }
    }
    autoFit() {
        if (!this.stage || !this.structureComp) return;
        try { this.stage.viewerControls.autoFit(1.3); } catch(e){}
    }
    reset() { this.autoFit(); }
    spin() {
        if (!this.stage) return;
        const p = this.stage.getParameters();
        this.stage.setParameters({ spin: !p.spin });
    }
    clear() {
        if (this.stage) this.stage.removeAllComponents();
        this.structureComp = null; this._cellComp = null; this.regionVis = {};
    }
    resize() { if (this.stage) this.stage.handleResize(); }
}

async function createViewer(id) {
    const v = new StructureViewer(id);
    await v.init();
    return v;
}
export { StructureViewer, createViewer };
