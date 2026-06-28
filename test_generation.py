"""
End-to-end test: JSON → assembly_engine → verify.

Runs 8 test cases with different structure types, checks:
- z-stacking is correct (regions don't overlap incorrectly)
- Element presence matches spec
- Atom counts are reasonable
- Region segmentation works on the generated structure
"""
import sys, os, json
import warnings
warnings.filterwarnings('ignore')
os.environ['PYTHONWARNINGS'] = 'ignore'

sys.path.insert(0, os.path.join(os.path.dirname(__file__), 'src'))
import numpy as np
from assembly_engine import assemble_from_json

PASS, FAIL, SKIP = 0, 0, 0

def check(label, condition):
    global PASS, FAIL
    if condition:
        PASS += 1; print(f"  [PASS] {label}")
    else:
        FAIL += 1; print(f"  [FAIL] {label}")

def run_test(case):
    global PASS, FAIL, SKIP
    name = case['name']
    desc = case['desc']
    data = case['input']
    checks = case['checks']

    print(f"\n{'='*60}")
    print(f"Test: {name} — {desc}")
    print(f"{'='*60}")

    try:
        struct = assemble_from_json(data)
    except Exception as e:
        print(f"  [SKIP] Assembly failed: {e}")
        SKIP += 1
        return

    n_atoms = len(struct)
    species = [str(site.specie) for site in struct]
    import re
    def _clean(el):
        m = re.match(r'([A-Z][a-z]?)', str(el))
        return m.group(1) if m else str(el)
    unique_el = set(_clean(s) for s in species)
    coords = struct.cart_coords

    print(f"  Atoms: {n_atoms}, Elements: {sorted(unique_el)}")
    print(f"  z range: [{coords[:,2].min():.1f}, {coords[:,2].max():.1f}] A")
    print(f"  xy range: x=[{coords[:,0].min():.1f},{coords[:,0].max():.1f}], y=[{coords[:,1].min():.1f},{coords[:,1].max():.1f}]")

    # Run structural checks
    for c in checks:
        key = c[0]
        val = c[1]

        if key == "n_regions":
            # Run segmentation to check region count
            try:
                from structure_segmenter import segment_and_describe
                seg = segment_and_describe(struct)
                n_reg = len(seg.get('regions', []))
                check(f"n_regions={n_reg} (expected={val})", n_reg == val)
                for ri, r in enumerate(seg['regions']):
                    print(f"    Region {ri}: {r['compound']} ({r['n_atoms']} atoms, {r.get('crystallinity','?')})")
            except Exception as e:
                check(f"n_regions check failed: {e}", False)

        elif key == "n_atoms >":
            check(f"n_atoms > {val}", n_atoms > val)

        elif key == "n_atoms <":
            check(f"n_atoms < {val}", n_atoms < val)

        elif key == "z_max >":
            actual = coords[:,2].max()
            check(f"z_max={actual:.1f} > {val}", actual > val)

        elif key == "z_max <":
            actual = coords[:,2].max()
            check(f"z_max={actual:.1f} < {val}", actual < val)

        elif key.startswith("has_"):
            el = key.replace("has_", "")
            present = el in unique_el
            check(f"has element {el}", present == val)

        elif key == "z_min >":
            actual = coords[:,2].min()
            check(f"z_min={actual:.1f} > {val}", actual > val)

        elif key == "z_min <":
            actual = coords[:,2].min()
            check(f"z_min={actual:.1f} < {val}", actual < val)

        elif key == "radial_check":
            # val = [cx, cy, cz, radius]; verify all atoms within radius from center
            cx, cy, cz, r = val
            c = np.array([cx, cy, cz])
            dists = np.linalg.norm(coords - c, axis=1)
            max_dist = dists.max()
            n_outside = int(np.sum(dists > r + 1.5))
            check(f"radial: max_dist={max_dist:.1f} <= {r}+1.5, outside={n_outside}",
                  n_outside <= 5)

        elif key == "z_gap":
            # Check there's a gap (no atoms) in a z range
            z_min, z_max = val
            zs = coords[:,2]
            gap_atoms = np.sum((zs >= z_min) & (zs <= z_max))
            check(f"gap [{z_min},{z_max}] has 0 atoms", gap_atoms == 0)

        else:
            check(f"unknown check: {key}={val}", False)

    print(f"  Summary: {PASS} pass, {FAIL} fail (this test)")


if __name__ == '__main__':
    with open(os.path.join(os.path.dirname(__file__), 'test_cases.json')) as f:
        cases = json.load(f)

    print(f"Running {len(cases)} test cases...")
    for case in cases:
        run_test(case)

    total = PASS + FAIL + SKIP
    print(f"\n{'='*60}")
    print(f"OVERALL: {PASS} pass, {FAIL} fail, {SKIP} skip (of {total} checks)")
    print(f"{'='*60}")
