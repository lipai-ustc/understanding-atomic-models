/**
 * crystal-viewer.js - Three.js crystal structure viewer (Crystal Toolkit style).
 *
 * Features:
 * - Spheres sized by covalent radius (per-element)
 * - Bond cylinders between bonded atoms
 * - Unit cell box with dashed edges
 * - Orthographic camera, proper lighting
 * - Rotation, zoom, pan
 */

// ===== Covalent radii (Angstrom) =====
const COVALENT_RADII = {
    H:0.31, He:0.28, Li:1.28, Be:0.96, B:0.84, C:0.76, N:0.71, O:0.66, F:0.57,
    Ne:0.58, Na:1.66, Mg:1.41, Al:1.21, Si:1.11, P:1.07, S:1.05, Cl:1.02,
    Ar:1.06, K:2.03, Ca:1.76, Sc:1.70, Ti:1.60, V:1.53, Cr:1.39, Mn:1.39,
    Fe:1.32, Co:1.26, Ni:1.24, Cu:1.32, Zn:1.22, Ga:1.22, Ge:1.20, As:1.19,
    Se:1.20, Br:1.20, Kr:1.16, Rb:2.20, Sr:1.95, Y:1.90, Zr:1.75, Nb:1.64,
    Mo:1.54, Tc:1.47, Ru:1.46, Rh:1.42, Pd:1.39, Ag:1.45, Cd:1.44, In:1.42,
    Sn:1.39, Sb:1.39, Te:1.38, I:1.39, Xe:1.40, Cs:2.44, Ba:2.15, La:2.07,
    Hf:1.75, Ta:1.70, W:1.62, Re:1.51, Os:1.44, Ir:1.41, Pt:1.36, Au:1.36,
    Hg:1.32, Tl:1.45, Pb:1.46, Bi:1.48, Po:1.40, Rn:1.50,
};

// ===== Jmol element colors =====
const JMOL_COLORS = {
    H:'#FFFFFF', He:'#D9FFFF', Li:'#CC80FF', Be:'#C2FF00', B:'#FFB5B5',
    C:'#909090', N:'#3050F8', O:'#FF0D0D', F:'#90E050', Ne:'#B3E3F5',
    Na:'#AB5CF2', Mg:'#8AFF00', Al:'#BFA6A6', Si:'#F0C8A0', P:'#FF8000',
    S:'#FFFF30', Cl:'#1FF01F', Ar:'#80D1E3', K:'#8F40D4', Ca:'#3DFF00',
    Sc:'#E6E6E6', Ti:'#BFC2C7', V:'#A6A6AB', Cr:'#8A99C7', Mn:'#9C7AC7',
    Fe:'#E06633', Co:'#F090A0', Ni:'#50D050', Cu:'#C88033', Zn:'#7D80B0',
    Ga:'#C28F8F', Ge:'#668F8F', As:'#BD80E3', Se:'#FFA100', Br:'#A62929',
    Kr:'#5CB8D1', Rb:'#702EB0', Sr:'#00FF00', Y:'#94FFFF', Zr:'#94E0E0',
    Nb:'#73C2C9', Mo:'#54B5B5', Tc:'#3B9E9E', Ru:'#248F8F', Rh:'#0A7D8C',
    Pd:'#006985', Ag:'#C0C0C0', Cd:'#FFD98F', In:'#A67573', Sn:'#668080',
    Sb:'#9E63B5', Te:'#D47A00', I:'#940094', Xe:'#429EB0', Cs:'#57178F',
    Ba:'#00C900', La:'#70D4FF', Hf:'#4DC2FF', Ta:'#4DA6FF', W:'#2194D6',
    Re:'#267DAB', Os:'#266696', Ir:'#175487', Pt:'#D0D0E0', Au:'#FFD123',
    Hg:'#B8B8D0', Tl:'#A6544D', Pb:'#575961', Bi:'#9E4FB5',
};

class CrystalViewer {
    constructor(elementId) {
        this.elId = elementId;
        this.scene = null;
        this.camera = null;
        this.renderer = null;
        this.controls = null;
        this.atoms = [];       // {x,y,z, element, radius}
        this.bonds = [];       // [[i,j], ...]
        this.lattice = null;   // {a,b,c, alpha,beta,gamma}
        this._meshes = [];     // all Three.js objects in scene
        this._cellLine = null;
        this._animId = null;
        this._autoSpin = false;
        this._sphereDetail = 2; // detail level (1=low, 2=med, 3=high)
    }

    async init() {
        if (this.scene) return;

        const THREE = window.THREE;
        if (!THREE) {
            document.getElementById(this.elId).innerHTML =
                '<div style="display:flex;align-items:center;justify-content:center;height:100%;color:#94a3b8;font-size:0.9rem;">Three.js not loaded</div>';
            return;
        }

        const el = document.getElementById(this.elId);
        const W = el.clientWidth || 800;
        const H = el.clientHeight || 600;

        // Scene
        this.scene = new THREE.Scene();
        this.scene.background = new THREE.Color('#ffffff');

        // Camera - orthographic
        const aspect = W / H;
        const d = 12;
        this.camera = new THREE.OrthographicCamera(-d*aspect, d*aspect, d, -d, -100, 200);
        this.camera.position.set(8, 5, 10);
        this.camera.lookAt(0, 0, 0);

        // Renderer
        this.renderer = new THREE.WebGLRenderer({ antialias: true, alpha: false });
        this.renderer.setSize(W, H);
        this.renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
        this.renderer.shadowMap.enabled = false;
        el.innerHTML = '';
        el.appendChild(this.renderer.domElement);

        // Lights
        const amb = new THREE.AmbientLight('#ffffff', 0.6);
        this.scene.add(amb);
        const dir1 = new THREE.DirectionalLight('#ffffff', 0.5);
        dir1.position.set(1, 1, 1);
        this.scene.add(dir1);
        const dir2 = new THREE.DirectionalLight('#ffffff', 0.3);
        dir2.position.set(-1, -0.5, -0.5);
        this.scene.add(dir2);

        // Controls - simple orbit
        this._setupControls(el);

        // Animation loop
        const animate = () => {
            this._animId = requestAnimationFrame(animate);
            if (this._autoSpin && this._group) {
                this._group.rotation.y += 0.005;
            }
            this.renderer.render(this.scene, this.camera);
        };
        animate();

        // Resize
        window.addEventListener('resize', () => this.resize());
    }

    _setupControls(el) {
        let isDown = false, lastX = 0, lastY = 0;
        let mode = 'rotate'; // rotate | pan | zoom
        el.addEventListener('mousedown', e => {
            isDown = true; lastX = e.clientX; lastY = e.clientY;
            mode = e.button === 1 || e.shiftKey ? 'pan' : 'rotate';
        });
        window.addEventListener('mouseup', () => { isDown = false; });
        window.addEventListener('mousemove', e => {
            if (!isDown || !this._group) return;
            const dx = e.clientX - lastX, dy = e.clientY - lastY;
            lastX = e.clientX; lastY = e.clientY;
            if (mode === 'rotate') {
                this._group.rotation.y += dx * 0.01;
                this._group.rotation.x += dy * 0.01;
            } else {
                this._group.position.x += dx * 0.02;
                this._group.position.y -= dy * 0.02;
            }
        });
        el.addEventListener('wheel', e => {
            if (!this._group) return;
            this._group.position.z += e.deltaY * 0.01;
            e.preventDefault();
        }, { passive: false });

        // Touch
        let t0 = null;
        el.addEventListener('touchstart', e => {
            if (e.touches.length === 1) {
                isDown = true; lastX = e.touches[0].clientX; lastY = e.touches[0].clientY;
                mode = 'rotate';
            } else if (e.touches.length === 2) {
                t0 = Math.hypot(e.touches[0].clientX - e.touches[1].clientX,
                               e.touches[0].clientY - e.touches[1].clientY);
                mode = 'zoom';
            }
        });
        el.addEventListener('touchmove', e => {
            if (!this._group) return;
            if (mode === 'rotate' && e.touches.length === 1) {
                const dx = e.touches[0].clientX - lastX;
                const dy = e.touches[0].clientY - lastY;
                lastX = e.touches[0].clientX; lastY = e.touches[0].clientY;
                this._group.rotation.y += dx * 0.01;
                this._group.rotation.x += dy * 0.01;
            } else if (mode === 'zoom' && e.touches.length === 2 && t0) {
                const t1 = Math.hypot(e.touches[0].clientX - e.touches[1].clientX,
                                     e.touches[0].clientY - e.touches[1].clientY);
                this._group.position.z += (t0 - t1) * 0.05;
                t0 = t1;
            }
        });
        el.addEventListener('touchend', () => { isDown = false; t0 = null; });
    }

    /**
     * Load structure from parsed atom data.
     * @param {Array} atoms - [{x, y, z, element}, ...] in Cartesian coords
     * @param {Object} lattice - {a, b, c, alpha, beta, gamma} or null
     * @param {Array} colors - optional per-atom hex colors
     */
    load(atoms, lattice, colors) {
        const THREE = window.THREE;
        if (!THREE || !this.scene) return;

        // Clear existing
        if (this._group) this.scene.remove(this._group);
        this._group = new THREE.Group();
        this.scene.add(this._group);

        this.atoms = atoms;
        this.lattice = lattice;

        // Compute bonds
        this.bonds = this._findBonds(atoms, lattice);

        // Sphere geometry cache
        const geoCache = {};

        for (let i = 0; i < atoms.length; i++) {
            const a = atoms[i];
            const r = COVALENT_RADII[a.element] || 0.7;
            const displayR = r * 0.65; // scale down for visibility
            const color = colors ? colors[i] : (JMOL_COLORS[a.element] || '#888888');

            const key = this._sphereDetail + '_' + displayR.toFixed(3);
            if (!geoCache[key]) {
                geoCache[key] = new THREE.SphereGeometry(displayR, 32, 32);
            }

            const mat = new THREE.MeshPhongMaterial({
                color: new THREE.Color(color),
                specular: '#333333',
                shininess: 30,
                flatShading: false,
            });

            const sphere = new THREE.Mesh(geoCache[key], mat);
            sphere.position.set(a.x, a.y, a.z);
            this._group.add(sphere);
        }

        // Draw bonds
        this._drawBonds(atoms);

        // Draw unit cell
        this._drawCell(lattice);

        // Center
        this._centerView(atoms);
    }

    _findBonds(atoms, lattice) {
        // Simple distance-based bond detection using covalent radii
        const bonds = [];
        const tolerance = 0.45; // Angstrom tolerance for bond detection
        for (let i = 0; i < atoms.length; i++) {
            const ri = COVALENT_RADII[atoms[i].element] || 0.7;
            for (let j = i + 1; j < atoms.length; j++) {
                const rj = COVALENT_RADII[atoms[j].element] || 0.7;
                const maxDist = (ri + rj) + tolerance;
                const dx = atoms[i].x - atoms[j].x;
                const dy = atoms[i].y - atoms[j].y;
                const dz = atoms[i].z - atoms[j].z;
                const d = Math.sqrt(dx*dx + dy*dy + dz*dz);
                if (d < maxDist && d > 0.1) {
                    bonds.push([i, j, d]);
                }
            }
        }
        return bonds;
    }

    _drawBonds(atoms) {
        const THREE = window.THREE;
        const cylGeo = new THREE.CylinderGeometry(0.08, 0.08, 1, 8, 1);
        const cylMat = new THREE.MeshPhongMaterial({
            color: '#555555',
            specular: '#222222',
            shininess: 20,
        });

        for (const [i, j, d] of this.bonds) {
            const a = atoms[i], b = atoms[j];
            const mid = [(a.x+b.x)/2, (a.y+b.y)/2, (a.z+b.z)/2];
            const dir = [b.x-a.x, b.y-a.y, b.z-a.z];
            const len = Math.sqrt(dir[0]*dir[0] + dir[1]*dir[1] + dir[2]*dir[2]);

            const cyl = new THREE.Mesh(cylGeo, cylMat);
            cyl.position.set(mid[0], mid[1], mid[2]);
            cyl.scale.set(1, len, 1);

            // Orient cylinder along bond direction
            const axis = new THREE.Vector3(0, 1, 0);
            const target = new THREE.Vector3(dir[0], dir[1], dir[2]).normalize();
            const quat = new THREE.Quaternion().setFromUnitVectors(axis, target);
            cyl.setRotationFromQuaternion(quat);

            this._group.add(cyl);
        }
    }

    _drawCell(lattice) {
        if (!lattice) return;
        const THREE = window.THREE;
        const { a, b, c, alpha, beta, gamma } = lattice;
        const r = Math.PI / 180;
        const v1 = new THREE.Vector3(a, 0, 0);
        const v2 = new THREE.Vector3(b * Math.cos(gamma*r), b * Math.sin(gamma*r), 0);
        const cb = Math.cos(beta*r), sg = Math.sin(gamma*r);
        const cy = sg > 1e-3 ? (Math.cos(alpha*r) - cb * Math.cos(gamma*r)) / sg : 0;
        const cz = Math.sqrt(Math.max(0, 1 - cb*cb - cy*cy)) * c;
        const v3 = new THREE.Vector3(c * cb, c * cy, cz);

        const corners = [
            new THREE.Vector3(0,0,0),
            v1.clone(),
            v2.clone(),
            v3.clone(),
            v1.clone().add(v2),
            v1.clone().add(v3),
            v2.clone().add(v3),
            v1.clone().add(v2).add(v3),
        ];

        const edges = [[0,1],[0,2],[0,3],[1,4],[1,5],[2,4],[2,6],[3,5],[3,6],[4,7],[5,7],[6,7]];

        const mat = new THREE.LineBasicMaterial({ color: '#333333', linewidth: 1, transparent: true, opacity: 0.5 });
        const pts = [];
        for (const [i, j] of edges) {
            pts.push(corners[i], corners[j]);
        }
        const geo = new THREE.BufferGeometry().setFromPoints(pts);
        this._cellLine = new THREE.LineSegments(geo, mat);
        this._group.add(this._cellLine);
    }

    _centerView(atoms) {
        if (!atoms.length) return;
        let cx = 0, cy = 0, cz = 0;
        for (const a of atoms) { cx += a.x; cy += a.y; cz += a.z; }
        cx /= atoms.length; cy /= atoms.length; cz /= atoms.length;
        // Shift group so center is at origin
        for (const child of this._group.children) {
            child.position.x -= cx;
            child.position.y -= cy;
            child.position.z -= cz;
        }
        // Reset camera
        this.camera.position.set(10, 6, 14);
        this.camera.lookAt(0, 0, 0);
    }

    spin(on) { this._autoSpin = on; }

    resize() {
        if (!this.renderer) return;
        const el = document.getElementById(this.elId);
        const W = el.clientWidth || 800;
        const H = el.clientHeight || 600;
        this.renderer.setSize(W, H);
        const aspect = W / H;
        const d = 12;
        this.camera.left = -d * aspect;
        this.camera.right = d * aspect;
        this.camera.top = d;
        this.camera.bottom = -d;
        this.camera.updateProjectionMatrix();
    }

    dispose() {
        if (this._animId) cancelAnimationFrame(this._animId);
        if (this._group) this.scene.remove(this._group);
        if (this.renderer) this.renderer.dispose();
    }
}

export { CrystalViewer };
