"""Simulations for the SM figure of standardised errors.

Protocol of the original figure, with the simulator Heun in log x: S = 50, r = 1, 1000 communities per
case, every species starting at x0 = 1/S, 1000 intervals between censuses with Delta t = 0.02 (1001 censuses, the
whole series) and one integration step per census; interaction sums without the own species.
  (a) sigma_env^2 = 0.1,  mu = 0,  sigma_int = 0
  (b) sigma_env^2 = 0.05, mu = -2, sigma_int^2 = 0.25
Writes output_simulations/validation_z/<case>/config.yaml and one file per community (about 230 kB each, 460 MB in
total: they can be deleted after running analyses/validation_z.R, and regenerated with the same seeds).
Usage (from simulations/):  python validation_z_design.py [case ...]
"""
import os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join("simulations", "output_simulations", "validation_z")
CASES = [("a", 0.10, 0.0, 0.0), ("b", 0.05, -2.0, 0.25)]
S, N_COMM, SEED = 50, 1000, 20261208

which = sys.argv[1:] or [c[0] for c in CASES]
for k, (case, se2, mu, si2) in enumerate(CASES):
    if case not in which:
        continue
    folder = os.path.join(OUT, case)
    os.makedirs(os.path.join(os.path.dirname(HERE), folder), exist_ok=True)
    cfg = os.path.join(os.path.dirname(HERE), folder, "config.yaml")
    open(cfg, "w").write("\n".join([
        "# Standardised errors (validation_z_design.py), case (%s)" % case,
        "path : '%s'" % folder.replace("\\", "/"), "dt : 0.02", "Nprint : 1", "Nsteps : 1000",
        "Nspecies : %d" % S, "Nextra : 0", "x0 : %.17g" % (1.0 / S), "burn_in : 0", "seed : %d" % (SEED + k),
        "r : 1", "mu : %g" % mu, "sigma2_int : %g" % si2, "sigma2_env : %g" % se2, "Nreal : %d" % N_COMM,
        "fmt : '%.7g'", ""]))
    print("case", case, flush=True)
    subprocess.run([sys.executable, os.path.join(HERE, "simulations_Nspecies_Dynamical_extra_species.py"), cfg],
                   check=True, stdout=subprocess.DEVNULL, cwd=os.path.dirname(HERE))
