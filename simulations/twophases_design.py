"""Simulated trajectories of Fig. S6 of the SM (the two ecological phases): one community of S = 50 species in each
phase, simulated with the full model (r = 1, no extra species, stationary start).

With mu = -10 and zeta_2 = 0.05, as the environmental transect of the validation (validation_design.py):
  SC: zeta_1 = 0.15 (alpha = 5.6), a census every 1/(5M), 1001 censuses: relative abundances stay inside the simplex
  QE: zeta_1 = 5 (alpha = 0.19), a census every 1/(50M), 10001 censuses (200 relaxation times 1/M), so that the path
      along the edges of the simplex shows
with M = 1/(1 - mu + zeta_1), sigma2_env = zeta_1 M, sigma2_int = zeta_2 / M and dt = 0.02. The figure uses the censuses
after the 500th.

Writes output_simulations/twophases/<phase>/config.yaml and the simulated series (about 2.6 MB in total).
Usage (from simulations/):  python twophases_design.py
"""
import os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join("output_simulations", "twophases")
MU, Z2, DT, SEED = -10.0, 0.05, 0.02, 20261220
CASES = [("SC", 0.15, 5, 1000), ("QE", 5.0, 50, 10000)]   # (phase, zeta_1, censuses per 1/M, censuses - 1)

for k, (name, z1, per, nsteps) in enumerate(CASES):
    M = 1 / (1 - MU + z1)
    folder = os.path.join(OUT, name); os.makedirs(folder, exist_ok=True)
    cfg = dict(path=folder.replace("\\", "/"), dt=DT, Nprint=int(round(1 / (per * M) / DT)), Nsteps=nsteps, Nspecies=50,
               Nextra=0, x0="stationary", burn_in="auto", seed=SEED + k, r=1.0, mu=MU, sigma2_int=Z2 / M,
               sigma2_env=z1 * M, Nreal=1, fmt="%.7g")
    path = os.path.join(folder, "config.yaml")
    with open(path, "w") as fh:
        fh.write(f"# Fig. S6 (twophases_design.py): {name}, zeta_1 = {z1}, zeta_2 = {Z2}, mu = {MU}\n")
        for key, v in cfg.items():
            fh.write(f"{key} : {v!r}\n" if isinstance(v, str) else f"{key} : {v}\n")
    print(name, "M = %.4f, census every %.3f" % (M, cfg["Nprint"] * DT), flush=True)
    subprocess.run([sys.executable, os.path.join(HERE, "simulations_Nspecies_Dynamical_extra_species.py"), path],
                   check=True, stdout=subprocess.DEVNULL)
