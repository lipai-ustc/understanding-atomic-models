#!/usr/bin/env python3
"""
relax_pt_cnt.py — Relax Pt cluster + capped CNT with Allegro.
Fixes C-C bonding to proper sp² (1.42A bonds, 3-coordinated carbon).

Usage on cluster:
    CUDA_VISIBLE_DEVICES=7 python relax_pt_cnt.py

Protocol:
  1. Read Pt_CNT_for_relax.cif
  2. Fix Pt atoms (keep cluster shape)
  3. Brief NVT at moderate T (1000K) to let C atoms rearrange
  4. Quench to 300K
  5. LBFGS relaxation to fix sp² bonding
  6. Output: Pt_CNT_relaxed.cif
"""

import os, sys, time
import numpy as np
from pathlib import Path
from ase.io import read, write
from ase import units
from ase.optimize import LBFGS
from ase.md.nvtberendsen import NVTBerendsen
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution
from ase.md import MDLogger
from ase.constraints import FixAtoms
from ase.calculators.mixing import SumCalculator
from ase.calculators.dftd3 import DFTD3
from nequip.ase import NequIPCalculator

# === Config ===
POT_PATH = "/public/home/lipai/nequip/Allegro-OAM-L__0.1.cuda.nequip.pth"
INPUT_CIF = "Pt_CNT_for_relax.cif"
OUTPUT_CIF = "Pt_CNT_relaxed.cif"

def main():
    print("Reading structure...")
    atoms = read(INPUT_CIF)

    # Fix Pt atoms (cluster should keep shape, C atoms move)
    symbols = np.array(atoms.get_chemical_symbols())
    pt_mask = symbols == 'Pt'
    constraint = FixAtoms(mask=pt_mask)
    atoms.set_constraint(constraint)

    print(f"Atoms: {len(atoms)} (Pt:{pt_mask.sum()}, C:{(~pt_mask).sum()})")

    # Setup Allegro + D3
    import torch
    device = 'cuda' if torch.cuda.is_available() else 'cpu'
    allegro = NequIPCalculator.from_compiled_model(
        compile_path=POT_PATH,
        chemical_species_to_atom_type_map=True,
        device=device,
    )
    d3 = DFTD3(xc="pbe", damping="bj")
    atoms.calc = SumCalculator([allegro, d3])

    # Step 1: Brief NVT at 1000K to let C atoms rearrange
    print("Step 1: NVT at 1000K (5 ps) — C atoms rearrange...")
    MaxwellBoltzmannDistribution(atoms, temperature_K=1000)
    dyn = NVTBerendsen(atoms, 1.0*units.fs, 1000, taut=0.5*1000*units.fs, fixcm=False)
    dyn.attach(MDLogger(dyn, atoms, 'md_relax.log', header=False, stress=False, mode='w'), interval=10)
    dyn.run(5000)  # 5 ps

    # Step 2: Quench to 300K
    print("Step 2: Quench 1000K -> 300K (10 ps)...")
    T = 1000.0; dT = -700.0/10000
    for step in range(10000):
        T += dT; dyn.set_temperature(T); dyn.run(1)

    # Step 3: Final relaxation
    print("Step 3: LBFGS relaxation...")
    opt = LBFGS(atoms, logfile='relax.log')
    opt.run(fmax=0.02)

    # Save
    write(OUTPUT_CIF, atoms)
    print(f"\nSaved: {OUTPUT_CIF}")

    # Analysis
    symbols_f = np.array(atoms.get_chemical_symbols())
    c_mask = symbols_f == 'C'
    coords = atoms.get_positions()
    z = coords[:,2]; r = np.sqrt((coords[:,0]-15)**2+(coords[:,1]-15)**2)

    if c_mask.sum() > 0:
        from scipy.spatial import KDTree
        c_xyz = coords[c_mask]; tree = KDTree(c_xyz)
        coord_l = []
        for ci in range(len(c_xyz)):
            d,_ = tree.query(c_xyz[ci], k=5); coord_l.append(np.sum(d[1:]<1.8))
        coord_arr = np.array(coord_l)
        sp2 = (coord_arr==3).sum()
        print(f"C sp²: {sp2}/{c_mask.sum()} ({100*sp2/c_mask.sum():.0f}%)")

    cap_mask = c_mask & (z > 28)
    if cap_mask.sum() > 0:
        print(f"Cap r: [{r[cap_mask].min():.2f},{r[cap_mask].max():.2f}]")


if __name__ == "__main__":
    main()
