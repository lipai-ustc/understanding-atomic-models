"""
structure_classifier.py - Classify structures and produce semantic descriptions.

Combines local descriptors, global metrics, and periodicity analysis
to produce semantic descriptions like:
- "Bulk crystal: diamond-cubic Si (Fd-3m, sg#227), 4-fold coordinated"
- "Amorphous: a-Si with tetrahedral short-range order (q_tet=0.97)"
"""

import numpy as np
from scipy.signal import find_peaks
from pymatgen.core import Structure
from structure_loader import StructureData
from local_descriptors import (
    get_neighbors, coordination_number, tetrahedral_order_parameter,
    octahedral_order_parameter, bond_angle_stats
)
from global_metrics import compute_rdf, crystallinity_index_from_rdf
from periodicity_detector import analyze_symmetry, detect_all_directions
from mineral_names import get_display_name, lookup_mineral_name


STRUCTURE_TYPES = {
    ('Si', 227): 'diamond-cubic',
    ('Ge', 227): 'diamond-cubic',
    ('C', 227): 'diamond-cubic',
    ('SiC', 216): 'zincblende (3C-SiC)',
    ('GaAs', 216): 'zincblende',
    ('InP', 225): 'rock-salt',
    ('TiN', 225): 'rock-salt',
    ('TaN', 225): 'rock-salt',
    ('WN', 225): 'rock-salt',
    ('HfO2', 225): 'fluorite (cubic)',
    ('ZrO2', 225): 'fluorite (cubic)',
    ('GaN', 186): 'wurtzite',
    ('SiC', 186): '4H-SiC (wurtzite-like)',
    ('W', 229): 'bcc',
    ('Cu', 225): 'fcc',
    ('Co', 225): 'fcc',
    ('Co', 194): 'hcp',
    ('Al2O3', 167): 'corundum (alpha-Al2O3)',
    ('HfO2', 14): 'baddeleyite (monoclinic)',
    ('ZrO2', 14): 'baddeleyite (monoclinic)',
    ('HfO2', 29): 'orthorhombic (Pca2_1)',
    ('HfO2', 137): 'tetragonal',
    ('Si3N4', 159): 'alpha-Si3N4',
    ('Si3N4', 176): 'beta-Si3N4',
    ('SiO2', 154): 'alpha-quartz',
    ('SiO2', 152): 'alpha-quartz',
    ('SiO2', 92): 'alpha-cristobalite',
    ('SiO2', 227): 'beta-cristobalite',
    ('CoSi2', 225): 'fluorite-type (CoSi2)',
    ('SiNi', 62): 'MnP-type (SiNi, Pnma)',
}


def get_composition_key(structure):
    """Get a normalized composition string for lookup."""
    return structure.composition.reduced_formula


def adaptive_cutoff(structure):
    """
    Estimate a robust cutoff for nearest-neighbor analysis.
    Samples atoms across ALL species to handle heterojunctions, and uses
    a generous cap to capture bonds in amorphous regions.
    """
    try:
        # Sample atoms from each distinct species for robustness
        from collections import defaultdict
        species_indices = defaultdict(list)
        for i, site in enumerate(structure):
            species_indices[site.specie.symbol].append(i)

        nn_dists = []
        for sp, indices in species_indices.items():
            # Sample up to 3 atoms per species
            sample = indices[:3]
            for i in sample:
                nbrs = structure.get_neighbors(structure[i], 4.0)
                if nbrs:
                    nn_dists.append(nbrs[0].nn_distance)

        if nn_dists:
            first_nn = float(np.median(nn_dists))
            cutoff = first_nn * 1.3
            # Use a generous cap: amorphous structures (a-HfO2, a-SiO2)
            # can have bonds up to ~2.5 Å
            cutoff = min(cutoff, 3.0)
            return cutoff
    except Exception:
        pass
    return 3.0


def classify_local_environment(structure, cutoff=3.0):
    """
    Classify the local bonding environment of each atom type.
    Returns dict: species -> dict with coordination, q_tet, q_oct.
    """
    neighbors = get_neighbors(structure, cutoff)
    cn = coordination_number(neighbors)
    q_tet = tetrahedral_order_parameter(neighbors)
    q_oct = octahedral_order_parameter(neighbors)

    species_list = [site.specie.symbol for site in structure]
    unique_species = sorted(set(species_list))

    env = {}
    for sp in unique_species:
        indices = [i for i, s in enumerate(species_list) if s == sp]
        cn_vals = [cn[i] for i in indices]
        q_tet_vals = [q_tet[i] for i in indices]
        q_oct_vals = [q_oct[i] for i in indices]

        cn_counts = {}
        for v in cn_vals:
            cn_counts[v] = cn_counts.get(v, 0) + 1
        dominant_cn = max(cn_counts, key=cn_counts.get)

        env[sp] = {
            'coordination_mean': float(np.mean(cn_vals)),
            'coordination_std': float(np.std(cn_vals)),
            'coordination_dominant': dominant_cn,
            'coordination_distribution': cn_counts,
            'q_tet_mean': float(np.mean(q_tet_vals)),
            'q_tet_std': float(np.std(q_tet_vals)),
            'q_oct_mean': float(np.mean(q_oct_vals)),
            'q_oct_std': float(np.std(q_oct_vals)),
        }

    return env


# Pauling electronegativity values
ELECTRONEGATIVITY = {
    'H': 2.20, 'Li': 0.98, 'Be': 1.57, 'B': 2.04, 'C': 2.55,
    'N': 3.04, 'O': 3.44, 'F': 3.98, 'Na': 0.93, 'Mg': 1.31,
    'Al': 1.61, 'Si': 1.90, 'P': 2.19, 'S': 2.58, 'Cl': 3.16,
    'K': 0.82, 'Ca': 1.00, 'Sc': 1.36, 'Ti': 1.54, 'V': 1.63,
    'Cr': 1.66, 'Mn': 1.55, 'Fe': 1.83, 'Co': 1.88, 'Ni': 1.91,
    'Cu': 1.90, 'Zn': 1.65, 'Ga': 1.81, 'Ge': 2.01, 'As': 2.18,
    'Se': 2.55, 'Br': 2.96, 'Rb': 0.82, 'Sr': 0.95, 'Y': 1.22,
    'Zr': 1.33, 'Nb': 1.60, 'Mo': 2.16, 'Ru': 2.20, 'Rh': 2.28,
    'Pd': 2.20, 'Ag': 1.93, 'Cd': 1.69, 'In': 1.78, 'Sn': 1.96,
    'Sb': 2.05, 'Te': 2.10, 'I': 2.66, 'Cs': 0.79, 'Ba': 0.89,
    'La': 1.10, 'Hf': 1.30, 'Ta': 1.50, 'W': 2.36, 'Re': 1.90,
    'Os': 2.20, 'Ir': 2.20, 'Pt': 2.28, 'Au': 2.54, 'Hg': 2.00,
    'Tl': 1.62, 'Pb': 2.33, 'Bi': 2.02,
}

METALS = {'Cu', 'W', 'Co', 'Fe', 'Ni', 'Au', 'Ag', 'Al', 'Pt', 'Pd',
          'Ti', 'Zr', 'Hf', 'V', 'Nb', 'Ta', 'Cr', 'Mo', 'Mn', 'Zn',
          'Ru', 'Rh', 'Os', 'Ir', 'Re', 'Cd', 'Hg'}
COVALENT_ELEMENTS = {'Si', 'Ge', 'C', 'B', 'P', 'As', 'Se', 'Te'}
ANIONS = {'O', 'N', 'F', 'Cl', 'S', 'Se', 'Te', 'Br', 'I'}


def infer_bonding_type(local_env, composition_str, structure):
    """
    Infer bonding type from electronegativity differences.

    Uses Pauling electronegativity: the difference between elements
    determines the bond character:
    - Pure element: metallic (if metal) or covalent (if semiconductor)
    - EN diff > 1.7: ionic
    - EN diff 1.0-1.7: polar covalent
    - EN diff 0.5-1.0: borderline polar covalent (metallic if all metals)
    - EN diff < 0.5: covalent
    """
    import numpy as np
    species = sorted(local_env.keys())
    n_species = len(species)

    # Single element
    if n_species == 1:
        sp = species[0]
        if sp in METALS:
            return 'metallic'
        if sp in COVALENT_ELEMENTS:
            return 'covalent'
        # Unknown single element: check EN (low EN -> metallic)
        en = ELECTRONEGATIVITY.get(sp, 2.0)
        return 'metallic' if en < 1.8 else 'covalent'

    # Multi-element: compute EN differences from neighbor pairs
    en_diffs = []
    for sp1 in species:
        en1 = ELECTRONEGATIVITY.get(sp1, 2.0)
        for sp2 in species:
            if sp1 < sp2:  # each pair once
                en2 = ELECTRONEGATIVITY.get(sp2, 2.0)
                en_diffs.append(abs(en1 - en2))

    if not en_diffs:
        return 'unknown'

    mean_diff = np.mean(en_diffs)

    if mean_diff > 1.7:
        return 'ionic'
    if mean_diff > 1.0:
        return 'polar_covalent'
    if mean_diff > 0.5:
        # Check if all species are metals
        all_metals = all(sp in METALS for sp in species)
        return 'metallic' if all_metals else 'polar_covalent'
    return 'covalent'


def describe_structure(structure_data, lang='zh'):
    """
    Full analysis of a structure, producing a semantic description.
    lang: 'zh' for Chinese output, 'en' for English output.
    """
    if lang not in ('zh', 'en'):
        lang = 'zh'

    _en = (lang == 'en')

    structure = structure_data.structure
    name = structure_data.name
    composition = get_composition_key(structure)

    # Symmetry analysis
    symmetry = analyze_symmetry(structure)
    periodicity = detect_all_directions(structure)

    # Local descriptors with adaptive cutoff
    cutoff = adaptive_cutoff(structure)
    local_env = classify_local_environment(structure, cutoff=cutoff)

    # Global metrics
    rdf = compute_rdf(structure, r_max=12.0, n_bins=300)
    crystallinity = crystallinity_index_from_rdf(rdf)

    # Bonding type
    bonding = infer_bonding_type(local_env, composition, structure)

    # Classification
    classification = periodicity['classification']
    sg_num = symmetry['spacegroup_number']
    sg_symbol = symmetry['spacegroup_symbol']

    # Determine structure type (with mineral/traditional names)
    if classification == 'amorphous':
        structure_type = 'amorphous-' + composition
    else:
        mineral_info = lookup_mineral_name(composition, sg_num)
        display_name = get_display_name(composition, sg_num, sg_symbol)

        if mineral_info.get('common') or mineral_info.get('mineral'):
            structure_type = display_name
        elif (composition, sg_num) in STRUCTURE_TYPES:
            structure_type = STRUCTURE_TYPES[(composition, sg_num)]
        else:
            structure_type = '%s (%s, sg#%d)' % (
                symmetry['crystal_system'], sg_symbol, sg_num)

        mineral_name = mineral_info.get('mineral')
        prototype_name = mineral_info.get('prototype')

    # Build description
    parts = []

    if classification == 'bulk_crystal':
        parts.append(('Bulk crystal' if _en else '体相晶体') + ': %s' % structure_type)
        if _en:
            parts.append('Space group %s (#%d)' % (sg_symbol, sg_num))
        else:
            parts.append('空间群: %s (#%d)' % (sg_symbol, sg_num))

        cs_labels_en = {'triclinic':'Triclinic','monoclinic':'Monoclinic','orthorhombic':'Orthorhombic','tetragonal':'Tetragonal','trigonal':'Trigonal','hexagonal':'Hexagonal','cubic':'Cubic'}
        cs_labels_zh = {'triclinic':'三斜','monoclinic':'单斜','orthorhombic':'正交','tetragonal':'四方','trigonal':'三方','hexagonal':'六方','cubic':'立方'}
        cs = symmetry['crystal_system']
        cs_label = cs_labels_en.get(cs, cs) if _en else cs_labels_zh.get(cs, cs)
        parts.append(('Crystal system' if _en else '晶系') + ': %s' % cs_label)

        for sp, env in sorted(local_env.items()):
            cn = env['coordination_dominant']
            cn_std = env['coordination_std']
            if _en:
                if cn_std < 0.01:
                    parts.append('%s: %d-fold coordinated' % (sp, cn))
                else:
                    parts.append('%s: ~%d-fold coordinated (std=%.1f)' % (sp, cn, cn_std))
            else:
                if cn_std < 0.01:
                    parts.append('%s: %d配位' % (sp, cn))
                else:
                    parts.append('%s: ~%d配位 (std=%.1f)' % (sp, cn, cn_std))

        if _en:
            parts.append('Bonding: %s' % bonding)
        else:
            bond_zh = {'metallic':'金属键','covalent':'共价键','polar_covalent':'极性共价键','ionic':'离子键','mixed':'混合键'}
            parts.append('成键: %s' % bond_zh.get(bonding, bonding))

    elif classification == 'amorphous':
        parts.append(('Amorphous' if _en else '非晶') + ': %s' % composition)
        parts.append('No long-range order (P1)' if _en else '无长程有序 (P1空间群)')
        for sp, env in sorted(local_env.items()):
            cn_mean = env['coordination_mean']
            cn_std = env['coordination_std']
            q_tet = env['q_tet_mean']
            q_oct = env['q_oct_mean']
            cn_dist = env['coordination_distribution']
            dist_str = ', '.join('%d:%d' % (k, v) for k, v in sorted(cn_dist.items()))
            if _en:
                parts.append('%s: mean CN=%.1f (std=%.1f), dist={%s}' % (sp, cn_mean, cn_std, dist_str))
            else:
                parts.append('%s: 平均配位数=%.1f (std=%.1f), 分布={%s}' % (sp, cn_mean, cn_std, dist_str))

            if _en:
                if q_tet > 0.5:
                    parts.append('%s: tetrahedral SRO (q_tet=%.2f)' % (sp, q_tet))
                elif q_oct > 0.3:
                    parts.append('%s: octahedral SRO (q_oct=%.2f)' % (sp, q_oct))
            else:
                if q_tet > 0.5:
                    parts.append('%s: 四面体短程有序 (q_tet=%.2f)' % (sp, q_tet))
                elif q_oct > 0.3:
                    parts.append('%s: 八面体短程有序 (q_oct=%.2f)' % (sp, q_oct))

        parts.append(('Bonding: %s' if _en else '成键: %s') % bonding)
        parts.append(('%d atoms in simulation cell' % len(structure)) if _en else ('模拟原胞内%d个原子' % len(structure)))

    elif classification == 'surface_or_slab':
        parts.append('Surface/slab structure' if _en else '表面/薄膜结构')
        axis_names = {'x':'x axis','y':'y axis','z':'z axis'} if _en else {'x':'x轴','y':'y轴','z':'z轴'}
        for axis_name, analysis in periodicity['direction_analysis'].items():
            if _en:
                status = 'periodic' if analysis['is_periodic'] else 'non-periodic'
                parts.append('  %s: %s' % (axis_names.get(axis_name, axis_name), status))
            else:
                status = '周期性' if analysis['is_periodic'] else '非周期性'
                parts.append('  %s: %s' % (axis_names.get(axis_name, axis_name), status))

    # Key features
    features = []
    if classification == 'bulk_crystal':
        if _en:
            features.append('Highly ordered (%d sym-ops)' % symmetry['symmetry_operations'])
        else:
            features.append('高度有序 (%d个对称操作)' % symmetry['symmetry_operations'])
        if symmetry['is_high_symmetry']:
            features.append('High symmetry structure' if _en else '高对称性结构')
        for sp, env in local_env.items():
            if _en:
                if env['q_tet_mean'] > 0.9:
                    features.append('%s has near-ideal tetrahedral coordination' % sp)
                elif env['q_oct_mean'] > 0.8:
                    features.append('%s has near-ideal octahedral coordination' % sp)
            else:
                if env['q_tet_mean'] > 0.9:
                    features.append('%s 具有近理想四面体配位' % sp)
                elif env['q_oct_mean'] > 0.8:
                    features.append('%s 具有近理想八面体配位' % sp)
            if env['coordination_std'] > 0.5:
                features.append('%s has mixed coordination' % sp if _en else '%s 具有混合配位环境' % sp)

    elif classification == 'amorphous':
        for sp, env in local_env.items():
            if env['q_tet_mean'] > 0.9:
                features.append('%s retains tetrahedral SRO' % sp if _en else '%s 保留四面体短程有序' % sp)
            if env['coordination_std'] > 0.3:
                features.append('%s has disordered coordination' % sp if _en else '%s 具有无序配位' % sp)
        if crystallinity['long_range_order'] < 0.3:
            features.append('No long-range structural order' if _en else '无长程结构序')
        if len(structure) > 50:
            features.append('Large simulation cell (%d atoms)' % len(structure) if _en else '大模拟原胞 (%d个原子)' % len(structure))

    description = '. '.join(parts)

    return {
        'name': name,
        'classification': classification,
        'structure_type': structure_type,
        'spacegroup': symmetry,
        'periodicity': periodicity,
        'local_env': local_env,
        'bonding_type': bonding,
        'crystallinity': crystallinity,
        'description': description,
        'key_features': features,
        'composition': composition,
        'n_atoms': len(structure),
        'cutoff_used': cutoff,
    }


def analyze_all_structures(cif_dir):
    """Analyze all structures in a directory and return results."""
    from structure_loader import load_cif_directory
    structures = load_cif_directory(cif_dir)
    results = {}
    for name, sd in sorted(structures.items()):
        results[name] = describe_structure(sd)
    return results


if __name__ == "__main__":
    from pathlib import Path
    project_root = Path(__file__).resolve().parent.parent
    cif_dir = str(project_root / "CIF" / "CIF")
    results = analyze_all_structures(cif_dir)

    for name, r in sorted(results.items()):
        print("=" * 70)
        print("STRUCTURE: {}".format(name))
        print("  {}".format(r['description']))
        if r['key_features']:
            print("  Key features:")
            for f in r['key_features']:
                print("    - {}".format(f))
        print()
