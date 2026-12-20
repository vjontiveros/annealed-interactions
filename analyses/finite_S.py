"""Check of the effective parameters with finite S (SM, Sec. S6.1): per-pair parameters and shape of the SAD of the
communities of S species simulated with them (simulations/finite_S_design.py).

For each dataset, with S the midpoint of the core and the per-pair parameters (mu, sigma_int) that correspond to the
estimates of Table I [kappa = 1/(1 - mu_hat/S), mu = kappa mu_hat, sigma_int = kappa sigma_int_hat/sqrt(1 - 1/S)]:
  alpha_hat            alpha of Table I (effective parameters in the DMFT relations of the main text);
  alpha_eff_S          alpha of the effective process of a species with finite S (SM, Eq. of zeta_1, zeta_2 for S
                       species), from the per-pair parameters: must equal alpha_hat (check of the inversion);
  alpha_per_pair       alpha of the per-pair parameters in the DMFT relations of the main text (S -> infinity);
  alpha_SAD            shape of the simulated SAD, <x>^2/Var(x) over all the censuses, species and communities
                       (alpha_SAD_p16, alpha_SAD_p84: percentiles 15.87 and 84.13 of the value of each community);
  alpha_SAD_mean_noise the same when every species receives the interaction noise averaged over species
                       (simulator option interaction_noise = 'mean'); share_noise = (alpha_SAD - alpha_SAD_mean_noise)
                       / (alpha_SAD - alpha_hat) is the part of the difference between alpha_SAD and alpha_hat due to
                       the smaller interaction noise of the most abundant species;
  alpha_kappa_star     alpha with the linear-order correction for the relaxation of the total abundance, which
                       replaces kappa by kappa*, 1/kappa* = (1 - 1/S)/kappa + (1/S)/(1 - mu (1 - 1/S));
and, from the simulations with the per-pair parameters, the compensation of the fluctuations of a species by the
others: dominant_fraction, mean fraction of the total abundance held by the most abundant species; slope_M_x_S,
S dE[M | x_i]/dx_i fitted to the 6 upper bins (15 % of the observations with the largest x_i) of 40 bins with equal
numbers of observations (0: the others compensate the growth of species i completely; 1: not at all); and
self_regulation_dominant = kappa - mu slope_M_x_S / S, the self-regulation implied for the most abundant species.

Outputs in output/finite_S/: finite_S.csv (one row per dataset), table_finiteS.tex (table of the SM) and finite_S.log.
Run from the repository root, after simulations/finite_S_design.py:  python analyses/finite_S.py   (about 1 min)
"""
from pathlib import Path
import numpy as np
import pandas as pd

SIM = Path("simulations/output_simulations/finite_S")
OUT = Path("output/finite_S")
P_INF, P_SUP = 15.87, 84.13
N_BINS, N_TOP = 40, 6                     # bins of x_i with equal numbers of observations; upper bins of the slope


def alpha_dmft(mu, se2, si2):
    """alpha of the DMFT relations of the main text (S -> infinity, r = 1)."""
    M = (1 - se2) / (1 - mu)
    Sig = 2 * M * (M + se2) / (2 - si2 * M)
    return M / (se2 + 0.5 * si2 * Sig)


def alpha_effective_S(mu, se2, si2, S, kappa=None):
    """alpha = kappa M / theta of the effective process of a species in a community of S species (per-pair mu and
    sigma_int^2, r = 1), with theta = sigma_env^2 + sigma_int^2 (1 - 1/S) Sigma / 2 and Sigma = M (M + theta/kappa).
    kappa = 1 + mu/S by default; another value gives the alpha with that self-regulation (kappa*)."""
    k = 1 + mu / S if kappa is None else kappa
    M = (1 - se2) / (1 - mu * (1 - 1 / S))
    g = 0.5 * si2 * (1 - 1 / S)
    return k * M / ((se2 + g * M ** 2) / (1 - g * M / k))


def load(folder):
    """(communities, censuses, S) array of the simulated abundances; communities that diverged are dropped."""
    files = sorted(folder.glob("Sim_*.txt.gz"), key=lambda p: int(p.name.split("_")[1]))
    X = [pd.read_csv(f, sep=r"\s+", header=None).to_numpy()[:, 1:] for f in files]
    ok = [x for x in X if np.isfinite(x).all() and (x > 0).all()]
    return np.array(ok), len(X) - len(ok)


def shape(X):
    """alpha_SAD of all the abundances and percentiles of the alpha_SAD of each community."""
    per = [x.mean() ** 2 / x.var() for x in X]
    return X.mean() ** 2 / X.var(), np.percentile(per, P_INF), np.percentile(per, P_SUP)


def compensation(X, mu, se2, S):
    """dominant_fraction, slope_M_x_S and self_regulation_dominant (see the module docstring)."""
    M = (1 - se2) / (1 - mu * (1 - 1 / S))                 # stationary mean of the community of S species
    x = X.ravel() / M
    m = np.repeat(X.mean(axis=2) / M, S)                   # M(t) of each observation x_i(t)
    edges = np.quantile(x, np.linspace(0, 1, N_BINS + 1))
    b = np.clip(np.searchsorted(edges, x, side="right") - 1, 0, N_BINS - 1)
    xb = np.array([x[b == j].mean() for j in range(N_BINS)])
    mb = np.array([m[b == j].mean() for j in range(N_BINS)])
    slope = np.polyfit(xb[-N_TOP:], mb[-N_TOP:], 1)[0] * S
    dominant = float((X.max(axis=2) / X.sum(axis=2)).mean())
    kap = 1 + mu / S
    return dominant, float(slope), float(kap - mu * slope / S)


def two_sig(v):
    """Two significant figures, as in Table I."""
    if v == 0 or not np.isfinite(v):
        return "0" if v == 0 else "--"
    d = max(0, 1 - int(np.floor(np.log10(abs(v)))))
    t = "%.*f" % (d, v)
    return "$%s$" % t if t.startswith("-") else t


def alpha_fmt(v):
    """alpha: two decimals if >= 1, two significant figures otherwise."""
    return "%.2f" % v if v >= 1 else two_sig(v)


points = pd.read_csv(SIM / "points.csv")
OUT.mkdir(parents=True, exist_ok=True)
rows, log = [], []
for _, p in points.iterrows():
    S, mu, se2, si2, kap = int(p.S), p.mu, p.sigma2_env, p.sigma2_int, p.kappa
    X, n_div = load(SIM / p.folder / "species")
    a_sad, a16, a84 = shape(X)
    row = dict(dataset=p.dataset, S=S, kappa=kap, mu_per_pair=mu, sigma_int_per_pair=np.sqrt(si2),
               sigma_env=np.sqrt(se2), alpha_hat=p.alpha_hat, alpha_eff_S=alpha_effective_S(mu, se2, si2, S),
               alpha_per_pair=alpha_dmft(mu, se2, si2), alpha_SAD=a_sad, alpha_SAD_p16=a16, alpha_SAD_p84=a84,
               communities=len(X), divergent=n_div)
    kstar = 1 / ((1 - 1 / S) / kap + (1 / S) / (1 - mu * (1 - 1 / S)))
    row.update(kappa_star=kstar, alpha_kappa_star=alpha_effective_S(mu, se2, si2, S, kstar))
    Xm, n_div_m = load(SIM / p.folder / "mean_noise")
    if len(Xm):
        b_sad, b16, b84 = shape(Xm)
        row.update(alpha_SAD_mean_noise=b_sad, alpha_SAD_mean_noise_p16=b16, alpha_SAD_mean_noise_p84=b84,
                   communities_mean_noise=len(Xm), share_noise=(a_sad - b_sad) / (a_sad - p.alpha_hat))
    dom, slope, selfreg = compensation(X, mu, se2, S)
    row.update(dominant_fraction=dom, slope_M_x_S=slope, self_regulation_dominant=selfreg)
    row.update(alpha_hat_vs_SAD=p.alpha_hat / a_sad - 1, alpha_per_pair_vs_SAD=row["alpha_per_pair"] / a_sad - 1,
               alpha_kappa_star_vs_hat=row["alpha_kappa_star"] / p.alpha_hat - 1)
    rows.append(row)
    txt = ("%-8s S=%3d kappa=%.3f mu=%.3g sigma_int=%.3g | alpha: Table I %.4g (effective process %.4g), per-pair "
           "DMFT %.4g, kappa* %.4g | alpha_SAD %.4g (%.4g-%.4g, n=%d) -> Table I %+.1f%%, per-pair %+.1f%% | "
           "mean noise %.4g (share %.2f) | dominant %.2f, S dE[M|x]/dx %.2f, self-regulation %.3f"
           % (p.dataset, S, kap, mu, np.sqrt(si2), p.alpha_hat, row["alpha_eff_S"], row["alpha_per_pair"],
              row["alpha_kappa_star"], a_sad, a16, a84, len(X), 100 * row["alpha_hat_vs_SAD"],
              100 * row["alpha_per_pair_vs_SAD"], row.get("alpha_SAD_mean_noise", np.nan),
              row.get("share_noise", np.nan), dom, slope, selfreg))
    print(txt, flush=True); log.append(txt)

R = pd.DataFrame(rows)
R.to_csv(OUT / "finite_S.csv", index=False, float_format="%.6g")
(OUT / "finite_S.log").write_text("\n".join(log) + "\n")

# table of the SM (Sec. S6.1)
L = ["% Table of the SM, Sec. S6.1 (analyses/finite_S.py): core size at the middle of the core interval, kappa, per-pair",
     "% parameters, alpha with the effective parameters (Table I) and with the per-pair parameters (S -> infinity), and",
     "% shape of the SAD of the simulated communities of S species (10 series of 3000 censuses).",
     "\\begin{tabular}{l" + "c" * len(R) + "}",
     " & " + " & ".join(R.dataset) + " \\\\", "\\hline",
     "$S$ & " + " & ".join(str(v) for v in R.S) + " \\\\",
     "$\\kappa$ & " + " & ".join("%.2f" % v for v in R.kappa) + " \\\\",
     "$\\mu$ (per pair) & " + " & ".join(two_sig(v) for v in R.mu_per_pair) + " \\\\",
     "$\\sigma_{\\rm int}$ (per pair) & " + " & ".join(two_sig(v) for v in R.sigma_int_per_pair) + " \\\\",
     "$\\widehat{\\alpha}$ (effective parameters) & " + " & ".join(alpha_fmt(v) for v in R.alpha_hat) + " \\\\",
     "$\\alpha$ (per-pair parameters, $S\\to\\infty$) & " + " & ".join(alpha_fmt(v) for v in R.alpha_per_pair) + " \\\\",
     "$\\alpha_{\\rm SAD}$ (simulated) & " + " & ".join(alpha_fmt(v) for v in R.alpha_SAD) + " \\\\",
     "\\end{tabular}"]
(OUT / "table_finiteS.tex").write_text("\n".join(L) + "\n")
print("->", OUT)
