"""Test the web.py internal generation logic."""
import sys
sys.path.insert(0, 'src')
sys.path.insert(0, '.')

from nl_parser import parse_natural_language
import web

print("=== Test heterojunction generation via web._generate_from_spec ===")
parsed = parse_natural_language('Si/SiO2')
spec_data = parsed.specs[0]
print("Spec:", spec_data)

try:
    result = web._generate_from_spec(spec_data)
    if result:
        print("Generated structure:", result['structure'].composition,
              "atoms:", len(result['structure']))
        print("Info:", result['info'])
    else:
        print("FAILED: returned None")
except Exception as e:
    import traceback
    traceback.print_exc()
    print("ERROR:", e)

print()
print("=== Test single crystal via _generate_from_spec ===")
parsed2 = parse_natural_language('Si')
spec_data2 = parsed2.specs[0]
print("Spec:", spec_data2)
result2 = web._generate_from_spec(spec_data2)
print("Generated:", result2['structure'].composition,
      "atoms:", len(result2['structure']))
