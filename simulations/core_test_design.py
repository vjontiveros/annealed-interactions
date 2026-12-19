"""Synthetic test of the core criterion (SM): communities of S = 50 interacting species plus 20 extra species.

Cases (3): a noise common to the interacting species of variance sigma2_common = 0, 0.05 and 0.10 per unit time
(0 is the model). The extra species are a new Gamma sample at each census (the simulator's default: mean 1e-3,
variance 1e-4), with fluctuations far outside the model. Community as in the example notebook:
mu = -2, sigma2_int = 0.01, sigma2_env = 0.1, r = 1, stationary start, a census every 0.2 (dt = 0.02, Nprint = 10),
1001 censuses; 20 communities per case, fixed seeds.

Writes, in output_simulations/core_test/: points.csv and <case>/config.yaml, and one file per community
(about 18 MB in total; they can be regenerated with the same seeds). Then run analyses/core_test.R and
analyses/core_test.py.
Usage (from simulations/):  python core_test_design.py [case ...]
"""
import csv, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join("output_simulations", "core_test")
N_COMM, SEED = 20, 20261219
BASE = dict(dt=0.02, Nprint=10, Nsteps=1000, Nspecies=50, Nextra=20, x0="stationary", burn_in="auto", r=1.0,
            mu=-2.0, sigma2_int=0.01, sigma2_env=0.1, mu_extra=1e-3, sigma2_extra=1e-4, Nreal=N_COMM, fmt="%.7g")
CASES = [(f"{k}_c{s2c:.2f}", s2c) for k, s2c in enumerate((0.0, 0.05, 0.10))]

os.makedirs(OUT, exist_ok=True)
with open(os.path.join(OUT, "points.csv"), "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["case", "sigma2_common", "S_true", "communities", "seed"])
    for k, (name, s2c) in enumerate(CASES):
        w.writerow([name, s2c, BASE["Nspecies"], N_COMM, SEED + k])
which = sys.argv[1:] or [c[0] for c in CASES]
for k, (name, s2c) in enumerate(CASES):
    if name not in which:
        continue
    folder = os.path.join(OUT, name); os.makedirs(folder, exist_ok=True)
    cfg = dict(BASE, path=folder.replace("\\", "/"), sigma2_common=s2c, seed=SEED + k)
    path = os.path.join(folder, "config.yaml")
    with open(path, "w") as fh:
        fh.write(f"# Synthetic test of the core criterion (core_test_design.py): {name}\n")
        for key, v in cfg.items():
            fh.write(f"{key} : {v!r}\n" if isinstance(v, str) else f"{key} : {v}\n")
    print(name, flush=True)
    subprocess.run([sys.executable, os.path.join(HERE, "simulations_Nspecies_Dynamical_extra_species.py"), path],
                   check=True, stdout=subprocess.DEVNULL)
