"""Core of each dataset by the three-regime criterion on the MWSS(S) curve.

Input:  output/inference/moments_<dataset>.csv (analyses/get_moments_loop.R); row i (from 0) <-> S = i + 3.
        A segment [a, b) of rows is the core S = a + 3, ..., b + 2.
Output: output/cores.csv with, for each dataset: S_lo, S_hi and S_mid of the core (midpoint, rounded up; the other
        scripts read S_mid from here), the two change points in row indices plus the length of the curve (as ruptures returns them), the median MWSS of the three
        segments and of the core, and the first S whose core includes a zero (if the data are available).

Run from the repository root:  python analyses/core_limits.py
(notebook/Example_simulation_and_analysis.ipynb imports core_three_regimes from this module.)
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


def core_three_regimes(mwss, S0=MIN_S, min_segment=MIN_SEGMENT):
    """(S_lo, S_hi, change points in rows + curve length, median MWSS of the three segments)."""
    w = np.asarray(mwss, dtype=float)
    c1, c2, n = rpt.Dynp(model="l1", min_size=min_segment, jump=1).fit(np.log(w)).predict(n_bkps=2)
    levels = tuple(float(np.median(w[a:b])) for a, b in ((0, c1), (c1, c2), (c2, n)))
    return S0 + c1, S0 + c2 - 1, (c1, c2, n), levels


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
    print(f"{'':16} {'core (S)':>10} {'change points (S)':>18}   {'MWSS of the three segments':<28} {'core median MWSS':>16}")
    for file_path in sorted(FOLDER.glob("moments_*.csv")):
        name = file_path.stem.removeprefix("moments_")
        df = pd.read_csv(file_path)
        if "MWSS" not in df.columns:
            print(f"{file_path.name}: skipped (no 'MWSS' column)")
            continue
        mwss = df["MWSS"].to_numpy()
        S_lo, S_hi, cps, levels = core_three_regimes(mwss)
        a, b = S_lo - MIN_S, S_hi - MIN_S + 1                 # rows [a, b) of the core
        core_median = float(np.median(mwss[a:b]))
        rows.append(dict(dataset=name, S_lo=S_lo, S_hi=S_hi, S_mid=(S_lo + S_hi + 1) // 2, row_start=a, row_end=b,
                         change_points=" ".join(map(str, cps)), mwss_levels=" ".join("%.4f" % v for v in levels),
                         mwss_median_core=core_median,
                         first_S_with_zeros=first_S_with_zeros(name, range(MIN_S, MIN_S + len(mwss)))))
        print(f"{name:16} {f'{S_lo}-{S_hi}':>10} {f'{cps[0] + MIN_S} and {cps[1] + MIN_S}':>18}   "
              f"{' / '.join('%.3f' % v for v in levels):<28} {core_median:>16.3f}")

    pd.DataFrame(rows).to_csv(OUT, index=False)
    print(f"Saved {OUT}")
