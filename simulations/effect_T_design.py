"""Simulations of the effect of T.

Runs the simulator (simulations_Nspecies_Dynamical_extra_species.py) with the configurations written by
`Rscript analyses/effect_T.R design` in output_simulations/effect_T/<dataset>/config.yaml: for each dataset, 200
communities with the core size of Table I (midpoint of the core), the T censuses of the series, the inferred r dt
and the Table I parameters converted to per-pair parameters (see analyses/effect_T.R). Stationary start (DMFT Gamma
of the per-pair parameters) with a burn-in of 5/M. One file per community in output_simulations/effect_T/<dataset>/.
Usage (from simulations/, after the design step, which runs from the repository root):
    python effect_T_design.py [dataset folder ...]
"""
import csv, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "output_simulations", "effect_T")
rows = list(csv.DictReader(open(os.path.join(OUT, "points.csv"))))
which = sys.argv[1:] or [r["folder"] for r in rows]
for r in rows:
    if r["folder"] not in which:
        continue
    print(r["dataset"], "S =", r["S"], "T =", r["T"], flush=True)
    subprocess.run([sys.executable, os.path.join(HERE, "simulations_Nspecies_Dynamical_extra_species.py"),
                    os.path.join(OUT, r["folder"], "config.yaml")], check=True, stdout=subprocess.DEVNULL,
                   cwd=os.path.dirname(HERE))
