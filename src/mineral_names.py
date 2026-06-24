"""
mineral_names.py - Traditional names for crystal structures.

Maps (composition, spacegroup_number) -> traditional name.
Sources: IMA mineral names, common names in semiconductor/ceramics fields,
and Materials Project naming conventions.
"""

# Comprehensive database of traditional names
# Format: (reduced_formula, sg_number) -> name
# Each entry has: mineral/common name, structure prototype name, description

MINERAL_NAMES = {
    # === Elements ===
    ('Si', 227): {'mineral': None, 'prototype': 'diamond', 'common': 'diamond-cubic Si'},
    ('Ge', 227): {'mineral': None, 'prototype': 'diamond', 'common': 'diamond-cubic Ge'},
    ('C', 227): {'mineral': 'diamond', 'prototype': 'diamond', 'common': 'diamond'},
    ('C', 186): {'mineral': 'lonsdaleite', 'prototype': 'hexagonal diamond', 'common': 'hexagonal diamond (lonsdaleite)'},

    # Metals
    ('Cu', 225): {'mineral': None, 'prototype': 'fcc', 'common': 'fcc copper'},
    ('Au', 225): {'mineral': None, 'prototype': 'fcc', 'common': 'fcc gold'},
    ('Ag', 225): {'mineral': None, 'prototype': 'fcc', 'common': 'fcc silver'},
    ('Al', 225): {'mineral': None, 'prototype': 'fcc', 'common': 'fcc aluminum'},
    ('W', 229): {'mineral': None, 'prototype': 'bcc', 'common': 'bcc tungsten'},
    ('Fe', 229): {'mineral': None, 'prototype': 'bcc', 'common': 'bcc iron (alpha-Fe)'},
    ('Cr', 229): {'mineral': None, 'prototype': 'bcc', 'common': 'bcc chromium'},
    ('Mo', 229): {'mineral': None, 'prototype': 'bcc', 'common': 'bcc molybdenum'},
    ('Co', 194): {'mineral': None, 'prototype': 'hcp', 'common': 'hcp cobalt'},
    ('Ti', 194): {'mineral': None, 'prototype': 'hcp', 'common': 'hcp titanium (alpha-Ti)'},
    ('Zn', 194): {'mineral': None, 'prototype': 'hcp', 'common': 'hcp zinc'},
    ('Ni', 225): {'mineral': None, 'prototype': 'fcc', 'common': 'fcc nickel'},
    ('Pt', 225): {'mineral': None, 'prototype': 'fcc', 'common': 'fcc platinum'},

    # === Simple binary compounds ===
    # NaCl-type (rock salt)
    ('NaCl', 225): {'mineral': 'halite', 'prototype': 'rock salt', 'common': 'rock salt (halite)'},
    ('TiN', 225): {'mineral': None, 'prototype': 'rock salt', 'common': 'rock-salt TiN'},
    ('TaN', 225): {'mineral': None, 'prototype': 'rock salt', 'common': 'rock-salt TaN'},
    ('ZrN', 225): {'mineral': None, 'prototype': 'rock salt', 'common': 'rock-salt ZrN'},
    ('MgO', 225): {'mineral': 'periclase', 'prototype': 'rock salt', 'common': 'rock-salt MgO (periclase)'},
    ('CaO', 225): {'mineral': None, 'prototype': 'rock salt', 'common': 'rock-salt CaO'},
    ('CoO', 225): {'mineral': None, 'prototype': 'rock salt', 'common': 'rock-salt CoO'},
    ('FeO', 225): {'mineral': 'wustite', 'prototype': 'rock salt', 'common': 'rock-salt FeO (wustite)'},
    ('NiO', 225): {'mineral': 'bunsenite', 'prototype': 'rock salt', 'common': 'rock-salt NiO (bunsenite)'},

    # CsCl-type
    ('CsCl', 221): {'mineral': None, 'prototype': 'CsCl', 'common': 'CsCl-type'},

    # Zincblende (sphalerite)
    ('ZnS', 216): {'mineral': 'sphalerite', 'prototype': 'zincblende', 'common': 'zincblende ZnS (sphalerite)'},
    ('GaAs', 216): {'mineral': None, 'prototype': 'zincblende', 'common': 'zincblende GaAs'},
    ('GaP', 216): {'mineral': None, 'prototype': 'zincblende', 'common': 'zincblende GaP'},
    ('InP', 216): {'mineral': None, 'prototype': 'zincblende', 'common': 'zincblende InP'},
    ('SiC', 216): {'mineral': 'moissanite-3C', 'prototype': 'zincblende', 'common': '3C-SiC (zincblende, moissanite)'},
    ('CdS', 216): {'mineral': 'greenockite', 'prototype': 'zincblende', 'common': 'zincblende CdS (greenockite)'},
    ('CdTe', 216): {'mineral': None, 'prototype': 'zincblende', 'common': 'zincblende CdTe'},
    ('CuCl', 216): {'mineral': 'nantokite', 'prototype': 'zincblende', 'common': 'zincblende CuCl (nantokite)'},

    # Wurtzite
    ('ZnS', 186): {'mineral': 'wurtzite', 'prototype': 'wurtzite', 'common': 'wurtzite ZnS'},
    ('GaN', 186): {'mineral': None, 'prototype': 'wurtzite', 'common': 'wurtzite GaN'},
    ('SiC', 186): {'mineral': 'moissanite-4H', 'prototype': 'wurtzite-like', 'common': '4H-SiC (wurtzite-like)'},
    ('InN', 186): {'mineral': None, 'prototype': 'wurtzite', 'common': 'wurtzite InN'},
    ('AlN', 186): {'mineral': None, 'prototype': 'wurtzite', 'common': 'wurtzite AlN'},
    ('ZnO', 186): {'mineral': None, 'prototype': 'wurtzite', 'common': 'wurtzite ZnO'},
    ('BeO', 186): {'mineral': 'bromellite', 'prototype': 'wurtzite', 'common': 'wurtzite BeO (bromellite)'},

    # === Oxides ===
    # Corundum (alpha-Al2O3)
    ('Al2O3', 167): {'mineral': 'corundum', 'prototype': 'corundum', 'common': 'alpha-Al2O3 (corundum)'},

    # Rutile
    ('TiO2', 136): {'mineral': 'rutile', 'prototype': 'rutile', 'common': 'rutile TiO2'},
    ('SnO2', 136): {'mineral': 'cassiterite', 'prototype': 'rutile', 'common': 'rutile SnO2 (cassiterite)'},
    ('GeO2', 136): {'mineral': None, 'prototype': 'rutile', 'common': 'rutile GeO2'},
    ('MnO2', 136): {'mineral': 'pyrolusite', 'prototype': 'rutile', 'common': 'rutile MnO2 (pyrolusite)'},

    # Fluorite (cubic MO2)
    ('CaF2', 225): {'mineral': 'fluorite', 'prototype': 'fluorite', 'common': 'fluorite CaF2'},
    ('HfO2', 225): {'mineral': None, 'prototype': 'fluorite', 'common': 'cubic HfO2 (fluorite-type)'},
    ('ZrO2', 225): {'mineral': None, 'prototype': 'fluorite', 'common': 'cubic ZrO2 (fluorite-type)'},
    ('CeO2', 225): {'mineral': None, 'prototype': 'fluorite', 'common': 'cubic CeO2 (fluorite-type, ceria)'},
    ('UO2', 225): {'mineral': 'uraninite', 'prototype': 'fluorite', 'common': 'fluorite-type UO2 (uraninite)'},
    ('ThO2', 225): {'mineral': 'thorianite', 'prototype': 'fluorite', 'common': 'fluorite-type ThO2 (thorianite)'},

    # Baddeleyite (monoclinic ZrO2/HfO2)
    ('ZrO2', 14): {'mineral': 'baddeleyite', 'prototype': 'baddeleyite', 'common': 'monoclinic ZrO2 (baddeleyite)'},
    ('HfO2', 14): {'mineral': None, 'prototype': 'baddeleyite', 'common': 'monoclinic HfO2 (baddeleyite-type)'},

    # Tetragonal HfO2/ZrO2
    ('HfO2', 137): {'mineral': None, 'prototype': 'tetragonal-fluorite', 'common': 'tetragonal HfO2'},
    ('ZrO2', 137): {'mineral': None, 'prototype': 'tetragonal-fluorite', 'common': 'tetragonal ZrO2'},

    # === Silica polymorphs ===
    ('SiO2', 154): {'mineral': 'alpha-quartz', 'prototype': 'alpha-quartz', 'common': 'alpha-quartz (SiO2)'},
    ('SiO2', 152): {'mineral': 'alpha-quartz', 'prototype': 'alpha-quartz', 'common': 'alpha-quartz (SiO2, enantiomorphic)'},
    ('SiO2', 92): {'mineral': 'alpha-cristobalite', 'prototype': 'alpha-cristobalite', 'common': 'alpha-cristobalite (SiO2)'},
    ('SiO2', 227): {'mineral': 'beta-cristobalite', 'prototype': 'beta-cristobalite', 'common': 'beta-cristobalite (SiO2)'},
    ('SiO2', 180): {'mineral': 'coesite', 'prototype': 'coesite', 'common': 'coesite (SiO2)'},
    ('SiO2', 121): {'mineral': 'stishovite', 'prototype': 'rutile', 'common': 'stishovite (SiO2, rutile-type)'},

    # === Silicides and intermetallics ===
    ('CoSi2', 225): {'mineral': None, 'prototype': 'fluorite', 'common': 'fluorite-type CoSi2'},
    ('NiSi', 62): {'mineral': None, 'prototype': 'MnP', 'common': 'MnP-type NiSi'},
    ('SiNi', 62): {'mineral': None, 'prototype': 'MnP', 'common': 'MnP-type SiNi'},

    # === Silicon nitride ===
    ('Si3N4', 159): {'mineral': None, 'prototype': 'alpha-Si3N4', 'common': 'alpha-Si3N4'},
    ('Si3N4', 176): {'mineral': None, 'prototype': 'beta-Si3N4', 'common': 'beta-Si3N4'},

    # === Perovskites ===
    ('BaTiO3', 221): {'mineral': None, 'prototype': 'perovskite', 'common': 'cubic BaTiO3 (perovskite)'},
    ('SrTiO3', 221): {'mineral': None, 'prototype': 'perovskite', 'common': 'cubic SrTiO3 (perovskite)'},
    ('CaTiO3', 62): {'mineral': 'perovskite', 'prototype': 'orthorhombic-perovskite', 'common': 'orthorhombic CaTiO3 (perovskite)'},

    # === Spinels ===
    ('MgAl2O4', 227): {'mineral': 'spinel', 'prototype': 'spinel', 'common': 'spinel MgAl2O4'},
    ('Fe3O4', 227): {'mineral': 'magnetite', 'prototype': 'spinel', 'common': 'spinel Fe3O4 (magnetite)'},

    # === Garnet ===
    ('Y3Al5O12', 230): {'mineral': None, 'prototype': 'garnet', 'common': 'YAG (Y3Al5O12 garnet)'},

    # === Spinel-type oxides ===
    ('Al2O3', 227): {'mineral': None, 'prototype': 'spinel', 'common': 'gamma-Al2O3 (spinel-type)'},

    # === Hexagonal perovskite variants ===
    ('BaTiO3', 194): {'mineral': None, 'prototype': 'hexagonal-perovskite', 'common': 'hexagonal BaTiO3 (6H perovskite)'},

    # === Zinc oxide minerals ===
    ('ZnO', 186): {'mineral': 'zincite', 'prototype': 'wurtzite', 'common': 'wurtzite ZnO (zincite)'},

    # === Copper oxides ===
    ('Cu2O', 225): {'mineral': 'cuprite', 'prototype': 'cuprite', 'common': 'cuprite Cu2O'},
    ('CuO', 53): {'mineral': 'tenorite', 'prototype': 'tenorite', 'common': 'tenorite CuO (monoclinic)'},

    # === Iron oxides ===
    ('Fe2O3', 167): {'mineral': 'hematite', 'prototype': 'corundum', 'common': 'alpha-Fe2O3 (hematite)'},
    ('Fe2O3', 227): {'mineral': 'maghemite', 'prototype': 'spinel', 'common': 'gamma-Fe2O3 (maghemite)'},
    ('Fe3O4', 227): {'mineral': 'magnetite', 'prototype': 'spinel', 'common': 'Fe3O4 (magnetite)'},

    # === Other important minerals ===
    ('CaCO3', 167): {'mineral': 'calcite', 'prototype': 'calcite', 'common': 'calcite CaCO3'},
    ('CaCO3', 62): {'mineral': 'aragonite', 'prototype': 'aragonite', 'common': 'aragonite CaCO3'},
    ('CaSO4', 63): {'mineral': 'anhydrite', 'prototype': 'anhydrite', 'common': 'anhydrite CaSO4'},
    ('CdI2', 164): {'mineral': None, 'prototype': 'CdI2', 'common': 'CdI2-type'},
    ('MoS2', 194): {'mineral': 'molybdenite', 'prototype': 'MoS2', 'common': 'MoS2-type (molybdenite)'},

    # === Zeolites and framework silicates ===
    ('SiO2', 122): {'mineral': 'zeolite-framework', 'prototype': 'zeolite', 'common': 'zeolite SiO2 framework'},

    # === Carbides and nitrides ===
    ('SiC', 216): {'mineral': 'moissanite-3C', 'prototype': 'zincblende', 'common': '3C-SiC (beta-SiC, moissanite)'},
    ('WC', 187): {'mineral': None, 'prototype': 'hexagonal-WC', 'common': 'hexagonal WC'},
}


def lookup_mineral_name(composition, sg_number):
    """
    Look up traditional name for a crystal structure.

    Args:
        composition: reduced formula string (e.g., 'Al2O3', 'Si')
        sg_number: space group number (int)

    Returns dict with:
        'mineral': IMA mineral name (or None)
        'prototype': structure prototype name
        'common': common/field name
    """
    key = (composition, sg_number)

    if key in MINERAL_NAMES:
        return MINERAL_NAMES[key]

    # Try to find by prototype matching
    # For unknown compositions, return None
    return {
        'mineral': None,
        'prototype': None,
        'common': None,
    }


def get_display_name(composition, sg_number, sg_symbol):
    """
    Get the best display name for a structure.

    Priority: common name > mineral name > prototype > (sg_symbol, sg#number)
    """
    info = lookup_mineral_name(composition, sg_number)

    if info.get('common'):
        return info['common']
    elif info.get('mineral'):
        return '%s (%s)' % (info['mineral'], composition)
    elif info.get('prototype'):
        return '%s-type %s' % (info['prototype'], composition)
    else:
        return '%s (%s, sg#%d)' % (composition, sg_symbol, sg_number)


if __name__ == "__main__":
    # Test
    tests = [
        ('Al2O3', 167),  # corundum
        ('Al2O3', 227),  # gamma-Al2O3
        ('Si', 227),     # diamond-Si
        ('TiO2', 136),   # rutile
        ('CaF2', 225),   # fluorite
        ('HfO2', 14),    # baddeleyite
        ('Fe2O3', 167),  # hematite
        ('Fe2O3', 227),  # maghemite
        ('SiO2', 154),   # alpha-quartz
        ('SiC', 216),    # 3C-SiC
        ('Cu2O', 225),   # cuprite
        ('BaTiO3', 221), # perovskite
    ]

    for comp, sg in tests:
        name = get_display_name(comp, sg, '?')
        info = lookup_mineral_name(comp, sg)
        print("%s sg#%d -> mineral=%s, prototype=%s, common=%s -> display: %s" % (
            comp, sg, info['mineral'], info['prototype'], info['common'], name))
