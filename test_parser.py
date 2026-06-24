"""Test NL parser on a suite of inputs."""
import sys
sys.path.insert(0, 'src')
from nl_parser import parse_natural_language as p

tests = ['Si', 'SiO2', 'amorphous SiO2', 'Si/SiO2', 'graphene@Pt',
         'Si nanowire', 'Si nanoparticle', 'BaTiO3 3x3x3',
         'TiN/HfO2', 'Si 薄膜', 'Si 纳米颗粒 半径8']
for t in tests:
    r = p(t)
    print('%-25s -> %-14s conf=%.2f | %s' % (t, r.spec_type, r.confidence, r.description))
