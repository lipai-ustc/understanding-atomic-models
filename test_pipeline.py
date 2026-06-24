"""End-to-end test of the web pipeline (serialization + analysis)."""
import sys
sys.path.insert(0, 'src')

from structure_generator import CrystalSpec
from api import generate, understand
from web_utils import (structure_to_dict, structure_to_mcif,
                       description_to_dict, segmentation_to_dict)
import json

print("=== Test 1: Si crystal ===")
spec = CrystalSpec(composition='Si')
r = generate(spec)
struct = r['structure']
print("Generated:", struct.composition, "atoms:", len(struct))

d = structure_to_dict(struct)
print("structure_to_dict OK, n_atoms:", d['n_atoms'], "formula:", d['formula'])

mcif = structure_to_mcif(struct)
print("mcif OK, length:", len(mcif))

desc = understand(struct, name='Si test')
dd = description_to_dict(desc)
print("description OK, classification:", dd['classification'],
      "type:", dd['structure_type'])

from structure_segmenter import segment_and_describe
seg = segment_and_describe(struct)
sd = segmentation_to_dict(seg)
print("segmentation OK, n_regions:", sd['n_regions'])

# Verify full JSON roundtrip
json_str = json.dumps({'structure': d, 'description': dd, 'segmentation': sd})
print("Full JSON serialization OK, length:", len(json_str))

print()
print("=== Test 2: SiO2 amorphous ===")
from structure_generator import AmorphousSpec
spec2 = AmorphousSpec(composition='SiO2')
r2 = generate(spec2)
struct2 = r2['structure']
print("Generated:", struct2.composition, "atoms:", len(struct2))
d2 = structure_to_dict(struct2)
print("structure_to_dict OK")

print()
print("=== Test 3: Heterojunction Si/SiO2 ===")
from nl_parser import parse_natural_language
parsed = parse_natural_language('Si/SiO2')
print("Parsed:", parsed.spec_type, "-", parsed.description)
print("Specs:", parsed.specs)

print()
print("All tests passed!")
