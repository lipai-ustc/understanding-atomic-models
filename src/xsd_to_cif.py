"""
xsd_to_cif.py - Convert Materials Studio XSD files to CIF format.

XSD is XML. Key elements:
- SpaceGroup: contains AVector, BVector, CVector (lattice), ITNumber
- Atom3d: contains XYZ (fractional coords), Components (element)
  - Atoms with ImageOf reference are symmetry-equivalent and should be skipped
"""

import os
import numpy as np
import xml.etree.ElementTree as ET
from pathlib import Path


def parse_vector(s):
    """Parse 'x,y,z' into [x, y, z]."""
    return [float(v) for v in s.split(',')]


def parse_xsd(filepath):
    """Parse an XSD file and extract crystal structure data."""
    try:
        with open(filepath, 'rb') as f:
            data = f.read()
        root = ET.fromstring(data)
    except Exception:
        return None

    # Find SpaceGroup element
    sg_elem = None
    for elem in root.iter():
        if elem.tag == 'SpaceGroup':
            sg_elem = elem
            break

    if sg_elem is None:
        return None

    avec = parse_vector(sg_elem.get('AVector'))
    bvec = parse_vector(sg_elem.get('BVector'))
    cvec = parse_vector(sg_elem.get('CVector'))
    sg_num = int(sg_elem.get('ITNumber', '1'))
    sg_name = sg_elem.get('GroupName', 'P1')

    # Find unique Atom3d elements (skip ImageOf = symmetry copies)
    atoms = []
    for elem in root.iter():
        if elem.tag != 'Atom3d':
            continue
        if elem.get('ImageOf') is not None:
            continue
        xyz = elem.get('XYZ')
        components = elem.get('Components')
        if components is None:
            continue
        if xyz is None:
            xyz = '0,0,0'
        coords = parse_vector(xyz)
        element = components.split(',')[0].strip()
        atoms.append({'element': element, 'frac_coords': coords})

    if not atoms:
        return None

    # Get structure name from root
    name = ''
    for elem in root.iter():
        if elem.tag == 'AtomisticTreeRoot':
            name = elem.get('Name', '')
            break

    return {
        'avec': avec, 'bvec': bvec, 'cvec': cvec,
        'space_group_number': sg_num,
        'space_group_name': sg_name,
        'atoms': atoms, 'name': name,
    }


def xsd_to_pymatgen(xsd_data):
    """Convert parsed XSD data to pymatgen Structure."""
    from pymatgen.core import Lattice, Structure

    matrix = np.array([xsd_data['avec'], xsd_data['bvec'], xsd_data['cvec']])
    lattice = Lattice(matrix)
    species = [a['element'] for a in xsd_data['atoms']]
    coords = [a['frac_coords'] for a in xsd_data['atoms']]
    sg_num = xsd_data['space_group_number']

    try:
        structure = Structure.from_spacegroup(
            sg_num, lattice, species, coords,
            coords_are_cartesian=False
        )
        return structure
    except Exception:
        try:
            structure = Structure(lattice, species, coords)
            return structure
        except Exception:
            return None


def convert_xsd_to_cif(xsd_path, cif_path):
    """Convert one XSD file to CIF."""
    xsd_data = parse_xsd(xsd_path)
    if xsd_data is None:
        return False, "No crystal structure"

    structure = xsd_to_pymatgen(xsd_data)
    if structure is None:
        return False, "Failed to build structure"

    try:
        structure.to(filename=str(cif_path), fmt="cif")
        n = len(structure)
        sg = xsd_data['space_group_number']
        return True, "OK (sg #%d, %d atoms)" % (sg, n)
    except Exception as e:
        return False, "CIF write failed: %s" % str(e)


def convert_directory(xsd_dir, cif_dir):
    """Convert all XSD files in a directory tree to CIFs."""
    xsd_dir = Path(xsd_dir)
    cif_dir = Path(cif_dir)
    cif_dir.mkdir(parents=True, exist_ok=True)

    xsd_files = list(xsd_dir.rglob("*.xsd"))
    results = []

    for xsd_path in sorted(xsd_files):
        rel = xsd_path.relative_to(xsd_dir)
        cif_path = cif_dir / rel.with_suffix('.cif')
        cif_path.parent.mkdir(parents=True, exist_ok=True)

        success, msg = convert_xsd_to_cif(xsd_path, cif_path)
        results.append({
            'xsd': str(xsd_path),
            'cif': str(cif_path),
            'success': success,
            'message': msg,
        })

    return results


if __name__ == "__main__":
    import sys
    if len(sys.argv) < 2:
        print("Usage: python xsd_to_cif.py <file.xsd> [output.cif]")
        sys.exit(1)
    test = sys.argv[1]
    data = parse_xsd(test)
    print("Parsed BaTiO3:")
    print("  SG:", data['space_group_number'], data['space_group_name'])
    print("  Lattice:", data['avec'], data['bvec'], data['cvec'])
    print("  Unique atoms:")
    for a in data['atoms']:
        print("    %s @ %s" % (a['element'], a['frac_coords']))

    s = xsd_to_pymatgen(data)
    if s:
        print("  pymatgen: %d atoms, formula %s" % (len(s), s.composition.reduced_formula))
    else:
        print("  Failed to build pymatgen structure")
