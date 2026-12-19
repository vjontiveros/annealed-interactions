"""Core of each dataset by the three-regime criterion on the MWSS(S) curve, with a safeguard on the NLL.

Criterion. log MWSS(S) is approximated by three constant levels (ruptures.Dynp, l1 cost, segments of at least 3
values of S) and the core is the middle segment. Safeguard: if adding one species raises the Gaussian negative
log-likelihood per transition (column NLL, R/compute_MWSS.R) by more than TAU = 1 nat, that species alone
multiplies the residual variance of the community by more than e^2; the core then ends at the previous species
and its start is the change point of a two-level segmentation of log MWSS up to there. Without such a jump
(as in the eight datasets, whose largest jump is 0.40 nats) the three-regime criterion applies unchanged.

Input:  output/inference/moments_<dataset>.csv (analyses/get_moments_loop.R); row i (from 0) <-> S = i + 3.
        A segment [a, b) of rows is the core S = a + 3, ..., b + 2.
Output: output/cores.csv with, for each dataset: S_lo, S_hi and S_mid of the core (midpoint, rounded up; the
        other scripts read S_mid from here), the two change points in row indices plus the length of the curve
        (as ruptures returns them), the median MWSS of the three segments and of the core, the criterion used,
        the largest NLL jump and its S, and the first S whose core includes a zero (if the data are available).

Run from the repository root:  python analyses/core_limits.py
(notebook/Example_simulation_and_analysis.ipynb imports core_limits from this module.)
"""
from pathlib import Path
import numpy as np
import pandas as pd
import ruptures as rpt

FOLDER = Path("output/inference")
DATA = Path("data/processed")
OUT = Path("output/cores.csv")
MIN_S = 3          # core size of row 0 (get_moments_loop.R starts at ranks = 3)
MIN_SEGMENT = 3    # minimum number of core sizes in each of the three segments
TAU = 1.0          # NLL safeguard: largest admissible rise of the NLL (nats per transition) when one species is added


def core_three_regimes(mwss, S0=MIN_S, min_segment=MIN_SEGMENT):
    """(S_lo, S_hi, change points in rows + curve length, median MWSS of the three segments)."""
    w = np.asarray(mwss, dtype=float)
    c1, c2, n = rpt.Dynp(model="l1", min_size=min_segment, jump=1).fit(np.log(w)).predict(n_bkps=2)
    levels = tuple(float(np.median(w[a:b])) for a, b in ((0, c1), (c1, c2), (c2, n)))
    return S0 + c1, S0 + c2 - 1, (c1, c2, n), levels


def core_limits(mwss, nll=None, tau=TAU, S0=MIN_S, min_segment=MIN_SEGMENT):
    """Core with the NLL safeguard. Returns a dict with S_lo, S_hi, change points (rows) + curve length, median
    MWSS of the segments, criterion ('three regimes' or 'NLL safeguard'), largest NLL jump and the S where it
    happens (the S of the species whose addition raises the NLL)."""
    w = np.asarray(mwss, dtype=float)
    out = dict(nll_max_jump=np.nan, nll_max_jump_S=np.nan)
    if nll is not None:
        jumps = np.diff(np.asarray(nll, dtype=float))          # jumps[k]: from row k to row k + 1 (S = S0 + k + 1)
        if np.isfinite(jumps).any():
            k = int(np.nanargmax(jumps))
            out.update(nll_max_jump=float(jumps[k]), nll_max_jump_S=S0 + k + 1)
        big = np.nonzero(jumps > tau)[0]
        if len(big):
            r_end = int(big[0]) + 1                             # rows [0, r_end): species before the jump
            if r_end >= 2 * min_segment:
                c1, _ = rpt.Dynp(model="l1", min_size=min_segment, jump=1).fit(np.log(w[:r_end])).predict(n_bkps=1)
            else:
                c1 = 0
            levels = tuple(float(np.median(w[a:b])) for a, b in ((0, c1), (c1, r_end), (r_end, len(w))) if b > a)
            out.update(S_lo=S0 + c1, S_hi=S0 + r_end - 1, change_points=(c1, r_end, len(w)), levels=levels,
                       criterion="NLL safeguard")
            return out
    S_lo, S_hi, cps, levels = core_three_regimes(w, S0, min_segment)
    out.update(S_lo=S_lo, S_hi=S_hi, change_points=cps, levels=levels, criterion="three regimes")
    return out


def first_S_with_zeros(name, S_values):
    """First core size whose S most abundant species include a zero (NA counted as zero), or ''."""
    path = DATA / f"{name}.RData"
    try:
        import pyreadr
        A = next(iter(pyreadr.read_r(str(path)).values())).apply(pd.to_numeric, errors="coerce")
    except Exception:          # pyreadr not installed or data not found: leave the column empty
        return ""
    A = A[A.sum(skipna=True).sort_values(ascending=False, kind="stable").index].fillna(0).to_numpy()
    for S in S_values:
        if (A[:, :S] == 0).any():
            return int(S)
    return ""


if __name__ == "__main__":      # run as a script; importing gives core_three_regimes alone
    rows = []
    print(f"{'':16} {'core (S)':>10} {'change points (S)':>18}   {'MWSS of the three segments':<28} {'core median MWSS':>16}"
          f"   criterion")
    for file_path in sorted(FOLDER.glob("moments_*.csv")):
        name = file_path.stem.removeprefix("moments_")
        df = pd.read_csv(file_path)
        if "MWSS" not in df.columns:
            print(f"{file_path.name}: skipped (no 'MWSS' column)")
            continue
        mwss = df["MWSS"].to_numpy()
        nll = df["NLL"].to_numpy() if "NLL" in df.columns else None   # analyses/add_nll.R for older files
        c = core_limits(mwss, nll)
        S_lo, S_hi, cps, levels = c["S_lo"], c["S_hi"], c["change_points"], c["levels"]
        a, b = S_lo - MIN_S, S_hi - MIN_S + 1                 # rows [a, b) of the core
        core_median = float(np.median(mwss[a:b]))
        rows.append(dict(dataset=name, S_lo=S_lo, S_hi=S_hi, S_mid=(S_lo + S_hi + 1) // 2, row_start=a, row_end=b,
                         change_points=" ".join(map(str, cps)), mwss_levels=" ".join("%.4f" % v for v in levels),
                         mwss_median_core=core_median, criterion=c["criterion"],
                         nll_max_jump=c["nll_max_jump"], nll_max_jump_S=c["nll_max_jump_S"],
                         first_S_with_zeros=first_S_with_zeros(name, range(MIN_S, MIN_S + len(mwss)))))
        print(f"{name:16} {f'{S_lo}-{S_hi}':>10} {f'{cps[0] + MIN_S} and {cps[1] + MIN_S}':>18}   "
              f"{' / '.join('%.3f' % v for v in levels):<28} {core_median:>16.3f}   {c['criterion']}, "
              f"largest NLL jump {c['nll_max_jump']:.3f} at S = {c['nll_max_jump_S']}")

    pd.DataFrame(rows).to_csv(OUT, index=False)
    print(f"Saved {OUT}")
