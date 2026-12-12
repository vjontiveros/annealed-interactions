"""Change points of the MWSS profile with PELT, for the user to choose the core interval.

For each output/inference/moments_<dataset>.csv, PELT segments the MWSS column and the script
prints every segment, both as row indices and as core sizes S. The core of each dataset is chosen
by the user from these segments (SM Sec. S3.1: the plateau of the MWSS between two change points)
and written, in S, in CHOSEN_CORES. The chosen cores are saved to output/cores.csv, which the later
analysis and figure scripts read. No core interval is assumed in advance.

Conversion: row i of moments_<dataset>.csv (counting from 0) corresponds to S = i + 3, because
get_moments_loop.R fits ranks = 3:ncol(data). ruptures returns segment ends as exclusive indices,
so a segment [a, b) holds rows a, ..., b - 1, i.e. core sizes S = a + 3, ..., b + 2.

Penalty: 0.5, and 0.1 for portal_rodents (to get more than one change point). If the plateau of a
dataset starts at S = 3, so that no change point bounds it from below, halve its penalty in PENALTY
until a lower change point appears.

Usage (from the repository root):
  1. python analyses/core_limits.py          prints the segments of every dataset
  2. write the chosen interval of each dataset, in S, in CHOSEN_CORES
  3. python analyses/core_limits.py          prints them again and writes output/cores.csv
"""

from pathlib import Path
import pandas as pd
import ruptures as rpt

FOLDER = Path("output/inference")
OUT = Path("output/cores.csv")
MIN_S = 3            # core size of row 0 (get_moments_loop.R starts at ranks = 3)
DEFAULT_PENALTY = 0.5
PENALTY = {"portal_rodents": 0.1}

# Core of each dataset chosen by the user from the printed segments, in S: {"dataset": (S_lo, S_hi)}
CHOSEN_CORES = {
    "bci":             (36, 103),
    "LZ_zoo":          (20,  64),
    "Muggelsee_zoo":   (33, 101),
    "Muggelsee_phyto": (59, 153),
    "ecnasap":         (54,  83),
    "portal_rodents":  (13,  29),
    "women_gut":       (11,  21),
    "WVirginia":       (57, 102),
}

rows, missing = [], []
for file_path in sorted(FOLDER.glob("moments_*.csv")):
    name = file_path.stem.removeprefix("moments_")
    df = pd.read_csv(file_path)
    if "MWSS" not in df.columns:
        print(f"{file_path.name}: skipped (no 'MWSS' column)")
        continue

    signal = df["MWSS"].to_numpy()
    pen = PENALTY.get(name, DEFAULT_PENALTY)
    change_points = rpt.Pelt(model="l1", jump=1).fit(signal).predict(pen=pen)

    print(f"{file_path.name}: penalty {pen:g}, change points (row indices) {change_points}")
    print(f"  {'segment':>8} {'rows':>12} {'S interval':>14} {'S midpoint':>11} {'median MWSS':>12}")
    for k, (a, b) in enumerate(zip([0] + change_points[:-1], change_points), start=1):
        s_lo, s_hi = a + MIN_S, b - 1 + MIN_S
        print(f"  {k:>8} {f'{a}-{b - 1}':>12} {f'[{s_lo}, {s_hi}]':>14} "
              f"{(s_lo + s_hi) // 2:>11} {pd.Series(signal[a:b]).median():>12.4f}")

    if name in CHOSEN_CORES:
        s_lo, s_hi = CHOSEN_CORES[name]
        print(f"  chosen core: S in [{s_lo}, {s_hi}], midpoint {(s_lo + s_hi) // 2}")
        rows.append(dict(dataset=name, penalty=pen, S_lo=s_lo, S_hi=s_hi, S_mid=(s_lo + s_hi) // 2))
    else:
        missing.append(name)
    print()

if missing:
    print("No core chosen yet for:", ", ".join(missing), "(add them to CHOSEN_CORES)")
if rows:
    pd.DataFrame(rows).to_csv(OUT, index=False)
    print(f"Saved {OUT} ({len(rows)} datasets)")
