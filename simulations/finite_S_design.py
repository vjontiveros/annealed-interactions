"""Simulations of the check of the effective parameters with finite S (SM, Sec. S6.1; analyses/finite_S.py).

For each dataset: 10 communities of S species, S the midpoint of the core (output/cores.csv), simulated with the full
model and the per-pair parameters that correspond to the estimates of Table I (output/estimates/estimates_core.csv):
    kappa = 1/(1 - mu_hat/S), mu = kappa mu_hat, sigma_int^2 = (kappa sigma_int_hat)^2/(1 - 1/S), sigma_env as in Table I,
with the inferred r dt as the census interval (integration step <= 0.02), 3000 censuses, stationary start (DMFT Gamma
of the per-pair parameters) with a burn-in of 10/M, M = (1 - sigma_env^2)/(1 - mu), and no detection limit.
Two cases per dataset, with the same seeds:
    species     the model (interaction noise (sigma^2/S) sum_{j!=i} x_j^2 for each species);
    mean_noise  every species receives the interaction noise averaged over species, sigma^2 (1 - 1/S) Sigma_S
                (simulator option interaction_noise = 'mean'), as in the effective process of one species.
Writes, in output_simulations/finite_S/: points.csv, <dataset>/<case>/config.yaml and one file per community (about
95 MB in total; regenerated with the same seeds, not included). Then run analyses/finite_S.py.
Usage (from simulations/):  python finite_S_design.py [dataset ...]      (about 2 min)
"""
import csv, math, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join("output_simulations", "finite_S")
N_COMM, N_CENSUSES, SEED, DT_MAX = 10, 3000, 20261211, 0.02
DATASETS = [("bci", "BCI"), ("LZ_zoo", "LZ"), ("Muggelsee_zoo", "LMz"), ("Muggelsee_phyto", "LMp"),
            ("ecnasap", "ECNASAP"), ("portal_rodents", "PP"), ("women_gut", "WG"), ("WVirginia", "NABBS")]
CASES = ("species", "mean_noise")

est = {r["dataset"]: r for r in csv.DictReader(open(os.path.join(ROOT, "output", "estimates", "estimates_core.csv")))}
cores = {r["dataset"]: r for r in csv.DictReader(open(os.path.join(ROOT, "output", "cores.csv")))}
which = sys.argv[1:] or [k for _, k in DATASETS]
os.makedirs(OUT, exist_ok=True)
rows = []
for j, (f, k) in enumerate(DATASETS):
    d = est[k]
    S = int(cores[f]["S_mid"])                                   # midpoint of the core
    mu_hat, s_int_hat, s_env = float(d["mu"]), float(d["sigma_int"]), float(d["sigma_env"])
    kap = 1 / (1 - mu_hat / S)                                   # per-pair parameters (SM, Sec. S6.1)
    mu, se2, si2 = kap * mu_hat, s_env ** 2, (kap * s_int_hat) ** 2 / (1 - 1 / S)
    M = (1 - se2) / (1 - mu)                                     # DMFT of the per-pair parameters (stationary start)
    if M <= 0 or si2 * M >= 2:
        raise ValueError(f"no stationary state for {k}")
    rdt = float(d["rdt"]); nsub = math.ceil(rdt / DT_MAX - 1e-9)
    folder = f"{j}_{k}"
    rows.append(dict(dataset=k, file=f, folder=folder, S=S, kappa=kap, mu_hat=mu_hat, sigma_int_hat=s_int_hat,
                     sigma_env=s_env, alpha_hat=float(d["alpha"]), mu=mu, sigma2_env=se2, sigma2_int=si2, rdt=rdt,
                     dt=rdt / nsub, Nprint=nsub, burn_in=10 / M, communities=N_COMM, censuses=N_CENSUSES,
                     seed=SEED + j))
    if k not in which:
        continue
    for case in CASES:
        path = os.path.join(OUT, folder, case); os.makedirs(path, exist_ok=True)
        cfg = dict(path=path.replace("\\", "/"), dt=rdt / nsub, Nprint=nsub, Nsteps=N_CENSUSES - 1, Nspecies=S,
                   Nextra=0, x0="stationary", burn_in=10 / M, seed=SEED + j, r=1.0, mu=mu, sigma2_int=si2,
                   sigma2_env=se2, Nreal=N_COMM, fmt="%.7g", interaction_noise="mean" if case == "mean_noise" else "species")
        with open(os.path.join(path, "config.yaml"), "w") as fh:
            fh.write(f"# Finite-S check (finite_S_design.py): {k}, S = {S}, per-pair parameters, case {case}\n")
            for key, v in cfg.items():
                fh.write(f"{key} : {v!r}\n" if isinstance(v, str) else f"{key} : {v}\n")
        print(k, case, "S =", S, flush=True)
        subprocess.run([sys.executable, os.path.join(HERE, "simulations_Nspecies_Dynamical_extra_species.py"),
                        os.path.join(path, "config.yaml")], check=True, stdout=subprocess.DEVNULL)
with open(os.path.join(OUT, "points.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("->", OUT)
