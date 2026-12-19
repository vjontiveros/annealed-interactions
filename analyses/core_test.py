"""Synthetic test of the core criterion (SM): core of each community of output/core_test/moments.csv
(analyses/core_test.R) with the criterion of analyses/core_limits.py (three regimes of log MWSS + NLL safeguard).

Cases: noise common to the 50 interacting species of variance s2c = 0 (the model), 0.05 and 0.10 per unit time; 20
extra species drawn independently from a Gamma distribution at each census.
Writes output/core_test/cores.csv (one row per community) and output/core_test/summary.csv (per case: fraction of
communities whose upper edge is the true S = 50, or within 45-55; median and range of S_lo and S_hi; how often the
safeguard applies; median MWSS inside and outside the community; estimates at S = 50 against the effective values).
Run from the repository root:  python analyses/core_test.py
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from core_limits import core_limits

IN = Path("output/core_test/moments.csv"); OUT = Path("output/core_test")
S_TRUE, MU, S2I, S2E, DT = 50, -2.0, 0.01, 0.1, 0.2
kap = 1 + MU / S_TRUE                              # effective values (SM, Sec. S6.1)
EFF = dict(mu=MU / kap, s=S2E, q=S2I * (1 - 1 / S_TRUE) / kap ** 2, K=1 / kap, rdt=DT)

m = pd.read_csv(IN)
rows = []
for (case, comm), g in m.groupby(["case", "community"], sort=False):
    g = g.sort_values("S")
    c = core_limits(g.MWSS.to_numpy(), g.NLL.to_numpy())
    at = g[g.S == S_TRUE].iloc[0]
    rows.append(dict(case=case, community=comm, S_lo=c["S_lo"], S_hi=c["S_hi"], criterion=c["criterion"],
                     nll_max_jump=c["nll_max_jump"], nll_max_jump_S=c["nll_max_jump_S"],
                     mwss_in=g.MWSS[g.S <= S_TRUE].median(), mwss_out=g.MWSS[g.S > S_TRUE].median(),
                     mu=at.mu, s=at["sigma_env2/r"], q=at.sigma_int2, K=at.r, rdt=at.r * abs(at.beta1)))
C = pd.DataFrame(rows)
C.to_csv(OUT / "cores.csv", index=False)

summ = []
for case, g in C.groupby("case", sort=False):
    d = dict(case=case, communities=len(g), S_hi_true=np.mean(g.S_hi == S_TRUE),
             S_hi_45_55=np.mean(g.S_hi.between(45, 55)), S_hi_median=g.S_hi.median(), S_hi_min=g.S_hi.min(),
             S_hi_max=g.S_hi.max(), S_lo_median=g.S_lo.median(), S_lo_min=g.S_lo.min(), S_lo_max=g.S_lo.max(),
             safeguard=np.mean(g.criterion == "NLL safeguard"), nll_jump_at_51=np.median(
                 [mm.NLL[mm.S == 51].iloc[0] - mm.NLL[mm.S == 50].iloc[0]
                  for _, mm in m[m.case == case].groupby("community")]),
             mwss_in=g.mwss_in.median(), mwss_out=g.mwss_out.median())
    for p, v in EFF.items():
        d[f"{p}_at_50_median"] = g[p].median(); d[f"{p}_effective"] = v
    summ.append(d)
S = pd.DataFrame(summ)
S.to_csv(OUT / "summary.csv", index=False)
pd.set_option("display.width", 200)
print(S[["case", "S_hi_true", "S_hi_45_55", "S_hi_median", "S_hi_min", "S_hi_max", "S_lo_median", "safeguard",
         "nll_jump_at_51", "mwss_in", "mwss_out"]].to_string(index=False))
print(S[["case"] + [f"{p}_at_50_median" for p in EFF]].round(4).to_string(index=False))
print("effective:", {k: round(v, 4) for k, v in EFF.items()})
