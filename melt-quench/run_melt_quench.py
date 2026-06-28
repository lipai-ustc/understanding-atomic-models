#!/usr/bin/env python3
"""
run_melt_quench.py — Generate amorphous structures via Allegro melt-quench MD.

Scans structures/<Tier>/<Composition>/POSCAR and runs melt-quench for each.
Auto-detects available GPUs and distributes jobs across them.

Usage on cluster:
    python run_melt_quench.py                     # all, 1 seed, auto-detect GPU
    python run_melt_quench.py Si                  # single composition
    python run_melt_quench.py SiO2 --seeds 5      # 5 disorder realizations
    python run_melt_quench.py --gpus 0,1,2,3 --seeds 3  # explicit GPUs
    python run_melt_quench.py --gpus all --seeds 3       # all detected GPUs
    python run_melt_quench.py --tier T1_semiconductor

Output: structures/<Tier>/<Composition>/melt_quench_output/seed_<N>/amorphous.cif

Protocol (designed to force melting in small periodic cells):
  0. Expand cell +15% vol + apply random 0.5A displacements (break lattice)
  1. Heat to T_melt*1.5 (NVT, 5 ps) - destroy crystallinity
     Check MSD: if atoms haven't moved >1.4A RMS, re-heat to T_melt*2.0
  2. NPT at T_melt (10 ps) - liquid equilibrates to correct density
  3. Quench T_melt -> 300K (NVT, 100 ps linear ramp)
  4. Equilibrate at 300K (NVT, 20 ps)
  5. Final relaxation (LBFGS, fmax=0.02)
  6. Output: amorphous.cif + traj + logs + volume_history.txt
"""

import os, sys, time, argparse, subprocess
import numpy as np
from pathlib import Path

from ase.io import read, write
from ase.io.trajectory import Trajectory
from ase import units
from ase.optimize import LBFGS
from ase.optimize.fire import FIRE
from ase.md.nvtberendsen import NVTBerendsen
from ase.md.nptberendsen import NPTBerendsen
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution
from ase.md import MDLogger
from ase.calculators.mixing import SumCalculator
from ase.calculators.dftd3 import DFTD3
from nequip.ase import NequIPCalculator

# ===== Configuration =====

MODEL_DIRS = [
    "/public/home/lipai/nequip",
    "/public/home/lipai/share/universal_MLFF_models/nequip_models",
]
MODEL_BASE = "Allegro-OAM-L__0.1"
STRUCT_DIR = Path(__file__).resolve().parent / "structures"

# ===== GPU Detection =====

def detect_gpus():
    """Detect available NVIDIA GPUs. Respects CUDA_VISIBLE_DEVICES if set."""
    # If user set CUDA_VISIBLE_DEVICES, respect it
    cvd = os.environ.get('CUDA_VISIBLE_DEVICES', '')
    if cvd and cvd != 'all':
        return [int(x.strip()) for x in cvd.split(',') if x.strip().isdigit()]

    # Otherwise query nvidia-smi
    try:
        out = subprocess.check_output(
            ["nvidia-smi", "--query-gpu=index,memory.free", "--format=csv,noheader,nounits"],
            timeout=5
        ).decode().strip().split('\n')
        gpus = []
        for line in out:
            idx, mem_free = line.split(',')
            if int(mem_free.strip()) > 1000:
                gpus.append(int(idx.strip()))
        return gpus
    except Exception:
        return []


def resolve_model_path():
    """Find the best available model file across all search dirs."""
    suffixes = [
        ".cuda.nequip.pth", ".gpu.nequip.pth",
        ".cuda.nequip.pt2", ".gpu.nequip.pt2",
        ".pth", ".pt2",
        ".cpu.nequip.pt2", ".nequip.pt2",
    ]
    for model_dir in MODEL_DIRS:
        for suffix in suffixes:
            path = os.path.join(model_dir, MODEL_BASE + suffix)
            if os.path.exists(path):
                return path
    searched = [os.path.join(d, MODEL_BASE + s) for d in MODEL_DIRS for s in suffixes[:3]]
    raise FileNotFoundError(f"No Allegro model found. Looked for: {searched}")


# ===== Melt-quench parameters =====

MELT_PARAMS = {
    "Si":     (3000, 100, 20),  "Ge":     (2500, 100, 20),
    "GaAs":   (2500, 100, 20),  "GaN":    (4000, 100, 20),
    "SiC":    (4000, 100, 20),  "ZnO":    (3500, 100, 20),
    "AlN":    (4500, 100, 20),
    "SiO2":   (4000, 100, 20),  "Al2O3":  (4500, 120, 20),
    "HfO2":   (5000, 120, 20),  "ZrO2":   (5000, 120, 20),
    "TiO2_rutile": (4000, 100, 20),
    "Y2O3":   (5000, 120, 20),  "La2O3":  (4500, 120, 20),
    "GeO2":   (3000, 100, 20),  "Si3N4":  (4500, 100, 20),
    "Ta2O5":  (5000, 120, 20),
    "Cu":     (2500, 100, 20),  "Al":     (2000, 80, 20),
    "W":      (5500, 150, 20),  "Ti":     (3000, 100, 20),
    "Ni":     (2800, 100, 20),  "Pt":     (3500, 100, 20),
    "Au":     (2500, 100, 20),  "Ag":     (2200, 100, 20),
    "TiN":    (5000, 100, 20),  "TaN":    (5500, 120, 20),
    "WN":     (5500, 120, 20),
    "B2O3":   (2500, 100, 20),  "MgO":    (5000, 100, 20),
    "CaO":    (5000, 100, 20),  "Li2O":   (3000, 100, 20),
    "P2O5":   (2000, 100, 20),  "Na2SiO3": (3500, 100, 20),
}
DEFAULT_PARAMS = (4000, 100, 20)


# ===== MD functions =====

def setup_calculator():
    model_path = resolve_model_path()
    # Auto-detect device from model filename and available hardware
    import torch
    if 'cuda' in model_path or 'gpu' in model_path:
        device = 'cuda' if torch.cuda.is_available() else 'cpu'
    else:
        device = 'cpu'
    allegro = NequIPCalculator.from_compiled_model(
        compile_path=model_path,
        chemical_species_to_atom_type_map=True,
        device=device,
    )
    d3 = DFTD3(xc="pbe", damping="bj")
    return SumCalculator([allegro, d3])


def relax(atoms, label, fmax=0.20):
    opt = LBFGS(atoms, logfile=f'{label}.log')
    opt.run(fmax=fmax)
    write(f"{label}.cif", atoms)


def run_nvt(atoms, T, total_ps, traj_file, log_file):
    MaxwellBoltzmannDistribution(atoms, temperature_K=T)
    dyn = NVTBerendsen(
        atoms, 1.0 * units.fs, T,
        taut=0.8 * 1000 * units.fs,
        fixcm=False,
    )
    traj = Trajectory(traj_file, 'w', atoms)
    dyn.attach(MDLogger(dyn, atoms, log_file, header=False, stress=False, mode='w'), interval=10)
    dyn.attach(traj.write, interval=10)
    dyn.run(int(total_ps * 1000))
    traj.close()


def run_npt(atoms, T, total_ps, traj_file, log_file, pressure=0.0):
    MaxwellBoltzmannDistribution(atoms, temperature_K=T)
    dyn = NPTBerendsen(
        atoms, 1.0 * units.fs, T,
        taut=0.5 * 1000 * units.fs,
        pressure=pressure * units.bar,
        taup=1.0 * 1000 * units.fs,
        compressibility=4.57e-5,
        fixcm=False,
    )
    traj = Trajectory(traj_file, 'w', atoms)
    dyn.attach(MDLogger(dyn, atoms, log_file, header=False, stress=True, mode='w'), interval=10)
    dyn.attach(traj.write, interval=10)
    dyn.run(int(total_ps * 1000))
    traj.close()


def run_quench(atoms, T_start, T_end, total_ps, traj_file, log_file):
    total_steps = int(total_ps * 1000)
    dT = (T_end - T_start) / total_steps
    MaxwellBoltzmannDistribution(atoms, temperature_K=T_start)
    dyn = NVTBerendsen(atoms, 1.0 * units.fs, T_start,
                       taut=0.8 * 1000 * units.fs, fixcm=False)
    traj = Trajectory(traj_file, 'w', atoms)
    dyn.attach(MDLogger(dyn, atoms, log_file, header=False, stress=False, mode='w'), interval=10)
    dyn.attach(traj.write, interval=10)
    T = T_start
    for _ in range(total_steps):
        T += dT
        dyn.set_temperature(T)
        dyn.run(1)
    traj.close()


def run_one(composition, tier, seed=0, gpu_id=None):
    """Run melt-quench for one composition+seed. Set CUDA_VISIBLE_DEVICES if gpu_id given."""
    if gpu_id is not None:
        os.environ['CUDA_VISIBLE_DEVICES'] = str(gpu_id)

    # Reduce PyTorch memory fragmentation
    os.environ.setdefault('PYTORCH_CUDA_ALLOC_CONF', 'expandable_segments:True')

    T_melt, quench_ps, equil_ps = MELT_PARAMS.get(composition, DEFAULT_PARAMS)
    poscar = STRUCT_DIR / tier / composition / "POSCAR"

    if not poscar.exists():
        print(f"  [SKIP] {tier}/{composition}: no POSCAR")
        return None

    np.random.seed(seed)
    work = STRUCT_DIR / tier / composition / "melt_quench_output" / f"seed_{seed}"
    work.mkdir(parents=True, exist_ok=True)
    cwd = os.getcwd()
    os.chdir(work)

    t0 = time.time()
    gpu_tag = f"GPU{gpu_id}" if gpu_id is not None else "CPU"
    print(f"  [{gpu_tag}] [{tier}/{composition}] seed={seed}  T_melt={T_melt}K  quench={quench_ps}ps")

    try:
        atoms = read(str(poscar))

        # --- Pre-melt randomization: break crystal periodicity ---
        # Small periodic cells superheat easily — no surfaces for nucleation.
        # Expand volume 15%, apply random displacements to destroy lattice.
        cell = atoms.get_cell()
        atoms.set_cell(cell * 1.15, scale_atoms=True)
        pos = atoms.get_positions()
        noise = np.random.normal(0, 0.5, pos.shape)
        atoms.set_positions(pos + noise)
        V_original = atoms.get_volume() / 1.15

        atoms.calc = setup_calculator()

        # --- Step 1: Break lattice at very high T ---
        T_break = int(T_melt * 1.5)
        print(f"    Pre-melt: +15% vol, random displ, heating to {T_break}K")
        run_nvt(atoms, T_break, 5, "traj_premelt.traj", "md_premelt.log")

        # Verify melting via MSD over last 2 ps
        if os.path.exists("traj_premelt.traj"):
            from ase.io.trajectory import Trajectory as TrajReader
            t = TrajReader("traj_premelt.traj")
            if len(t) > 20:
                ref = t[-20].get_positions()
                final = t[-1].get_positions()
                msd = np.mean(np.sum((final - ref)**2, axis=1))
                print(f"    MSD (last 2ps): {msd:.2f} A^2")
                if msd < 2.0:
                    T_break2 = int(T_melt * 2.0)
                    print(f"    Not melted, re-heating to {T_break2}K")
                    run_nvt(atoms, T_break2, 5, "traj_premelt2.traj", "md_premelt2.log")

        # --- Step 2: NPT at T_melt (liquid equilibrates density) ---
        run_npt(atoms, T_melt, 10, "traj_npt.traj", "md_npt.log")

        # --- Step 3: Quench to 300K (NVT) ---
        run_quench(atoms, T_melt, 300, quench_ps, "traj_quench.traj", "md_quench.log")

        # --- Step 4: Equilibrate at 300K (NVT) ---
        run_nvt(atoms, 300, equil_ps, "traj_equil.traj", "md_equil.log")

        # --- Step 5: Final relax ---
        relax(atoms, "relax_final", fmax=0.02)

        write("amorphous.cif", atoms)
        write("CONTCAR", atoms)
        energy = atoms.get_potential_energy()
        V_amorph = atoms.get_volume()
        vol_change = (V_amorph - V_original) / V_original * 100

        with open("OSZICAR", 'w') as f:
            f.write(f"# pot  = Allegro + D3-BJ\n")
            f.write(f"# comp = {composition}, seed = {seed}\n")
            f.write(f"# T_melt = {T_melt} K, T_break = {T_break} K\n")
            f.write(f"# quench -> 300 K over {quench_ps} ps\n")
            f.write(f"# V_crystal = {V_original:.1f} A^3\n")
            f.write(f"# V_amorph  = {V_amorph:.1f} A^3\n")
            f.write(f"# dV = {vol_change:+.1f}%\n")
            f.write(f"E0 F= 0 0 {energy:.4f}\n")

        with open("volume_history.txt", 'w') as f:
            mass = atoms.get_masses().sum()
            f.write(f"# {composition} seed={seed}\n")
            f.write(f"V_crystal  {V_original:.2f}\n")
            f.write(f"V_amorph   {V_amorph:.2f}\n")
            f.write(f"delta_V_pct {vol_change:+.2f}\n")
            f.write(f"density_crystal {mass/V_original:.3f}\n")
            f.write(f"density_amorph  {mass/V_amorph:.3f}\n")

        elapsed = time.time() - t0
        print(f"    done in {elapsed/60:.1f} min, E={energy:.2f} eV, "
              f"dV={vol_change:+.1f}%, {len(atoms)} atoms")
        os.chdir(cwd)
        return str(work / "amorphous.cif")

    except Exception as e:
        print(f"    [FAIL] {e}")
        import traceback
        traceback.print_exc()
        os.chdir(cwd)
        return None


def find_all_compositions():
    comps = []
    for tier_dir in sorted(STRUCT_DIR.iterdir()):
        if not tier_dir.is_dir():
            continue
        for comp_dir in sorted(tier_dir.iterdir()):
            if not comp_dir.is_dir():
                continue
            if (comp_dir / "POSCAR").exists():
                comps.append((comp_dir.name, tier_dir.name))
    return comps


# ===== Main =====

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("composition", nargs="?", default="all")
    parser.add_argument("--seeds", type=int, default=1)
    parser.add_argument("--tier", default=None)
    parser.add_argument("--gpus", default="auto",
                        help="GPU indices (e.g. '0,1,2,3'), 'all', or 'auto'")
    args = parser.parse_args()

    all_comps = find_all_compositions()
    if args.tier:
        all_comps = [(c, t) for c, t in all_comps if t == args.tier]
    elif args.composition != "all":
        all_comps = [(c, t) for c, t in all_comps if c == args.composition]

    if not all_comps:
        print("No compositions found.")
        sys.exit(1)

    # Resolve GPUs
    available_gpus = detect_gpus()
    if args.gpus == "all":
        gpus = available_gpus
    elif args.gpus == "auto":
        gpus = available_gpus if available_gpus else [None]  # None = CPU
    else:
        gpus = [int(x.strip()) for x in args.gpus.split(",")]

    if gpus == [None]:
        print(f"GPU: none detected, running on CPU")
    else:
        print(f"GPU: {gpus} (from nvidia-smi, {len(gpus)} available)")

    model_path = resolve_model_path()
    print(f"Model: {model_path}")

    # Build job list: (composition, tier, seed, gpu_id)
    jobs = []
    for i, (comp, tier) in enumerate(all_comps):
        for seed in range(args.seeds):
            gpu_id = gpus[i % len(gpus)] if gpus else None
            jobs.append((comp, tier, seed, gpu_id))

    n_gpu = len(gpus)
    print(f"Jobs: {len(all_comps)} comps x {args.seeds} seeds = {len(jobs)} total")
    print(f"Per GPU: ~{len(jobs)//max(n_gpu,1)} jobs each")
    print(f"{'='*60}")

    # Run sequentially (each job sets its own CUDA_VISIBLE_DEVICES)
    # For true multi-GPU parallelism, submit separate processes:
    #   CUDA_VISIBLE_DEVICES=0 python run_melt_quench.py --gpus 0 &
    #   CUDA_VISIBLE_DEVICES=1 python run_melt_quench.py --gpus 1 &
    ok, fail = 0, 0
    for comp, tier, seed, gpu_id in jobs:
        result = run_one(comp, tier, seed, gpu_id)
        if result:
            ok += 1
        else:
            fail += 1

    print(f"\n{'='*60}")
    print(f"Done: {ok} success, {fail} failed, {len(jobs)} total")


if __name__ == "__main__":
    main()
