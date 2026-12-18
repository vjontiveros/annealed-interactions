"""Validation simulations: two transects across the SC-QE transition.

Model: simulations_Nspecies_Dynamical_extra_species.py (stochastic GLV with annealed interactions, Heun in log x),
with S = 200, r = 1, mu = -10. True points from the DMFT (S -> infinity): M = r/(1 - mu + y1),
sigma_env^2 = y1 M, sigma_int^2 = y2/M.
  environmental transect (y2 = 0.05):  y1 = 0.30, 0.95, 1.6, 5, 10
  interaction transect (y1 = 0.05):    y2 = 0.425, 0.95, 1.21, 1.35
100 communities per point. Sampling: census interval r dt = 1/(50 M), T = 200 censuses (the first 15 give the
short series of the tables), start from the stationary Gamma of the DMFT with a burn-in of 5/M. Integration step:
the census interval divided by the smallest integer that gives a step <= 0.02. The detection limit (1e-3 M: values
below it are zeros) is applied in the analysis, not here.

This script writes, in output_simulations/validation/:
  points.csv                      true parameters of each point
  <point>/config.yaml             configuration of the simulator for that point
and runs the simulator for each point (one file per community in <point>/).
Usage (from simulations/):  python validation_design.py [point index ...]
"""
import csv, math, os, subprocess, sys

S, R, MU, TAU, T_CENSUSES, N_COMM, SEED = 200, 1.0, -10.0, 50, 200, 100, 20261208
POINTS = ([("environmental", y1, 0.05) for y1 in (0.30, 0.95, 1.6, 5, 10)]
          + [("interactions", 0.05, y2) for y2 in (0.425, 0.95, 1.21, 1.35)])
OUT = os.path.join("output_simulations", "validation")
HERE = os.path.dirname(os.path.abspath(__file__))

rows = []
for ip, (transect, y1, y2) in enumerate(POINTS):
    M = R / (1 - MU + y1)
    se2, si2 = y1 * M, y2 / M
    Sig = 2 * M * (M + se2) / (2 - si2 * M)
    theta = se2 + 0.5 * si2 * Sig
    rdt = 1 / (TAU * M)
    n_sub = max(1, math.ceil(rdt / 0.02 - 1e-9))
    name = "%d_%s_y1_%g_y2_%g" % (ip, transect, y1, y2)
    rows.append(dict(point=ip, folder=name, transect=transect, y1=y1, y2=y2, alpha=M / theta, M=M,
                     sigma2_env=se2, sigma2_int=si2, mu=MU, S=S, census_interval=rdt, dt=rdt / n_sub,
                     Nprint=n_sub, censuses=T_CENSUSES, communities=N_COMM, seed=SEED + ip))
    os.makedirs(os.path.join(OUT, name), exist_ok=True)
    cfg = "\n".join([
        "# Validation point %d (validation_design.py): %s transect, y1 = %g, y2 = %g, alpha = %.4g"
        % (ip, transect, y1, y2, M / theta),
        "path : '%s'" % os.path.join(OUT, name).replace("\\", "/"),
        "dt : %.17g" % (rdt / n_sub), "Nprint : %d" % n_sub, "Nsteps : %d" % (T_CENSUSES - 1),
        "Nspecies : %d" % S, "Nextra : 0", "x0 : stationary", "burn_in : auto", "seed : %d" % (SEED + ip),
        "r : %g" % R, "mu : %g" % MU, "sigma2_int : %.17g" % si2, "sigma2_env : %.17g" % se2,
        "Nreal : %d" % N_COMM, "fmt : '%.7g'", ""])
    open(os.path.join(OUT, name, "config.yaml"), "w").write(cfg)

with open(os.path.join(OUT, "points.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

which = [int(a) for a in sys.argv[1:]] or range(len(POINTS))
for ip in which:
    cfg = os.path.join(OUT, rows[ip]["folder"], "config.yaml")
    print("point", ip, rows[ip]["folder"], flush=True)
    subprocess.run([sys.executable, os.path.join(HERE, "simulations_Nspecies_Dynamical_extra_species.py"), cfg],
                   check=True, stdout=subprocess.DEVNULL)
