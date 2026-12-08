"""Change points of the MWSS profile with PELT, for the user to choose the core interval.

For each output/inference/moments_<dataset>.csv, PELT segments the MWSS column and the script
prints every change point and every segment, both as row indices and as core sizes S.

Conversion: row i of moments_<dataset>.csv (counting from 0) corresponds to S = i + 3, because
get_moments_loop.R fits ranks = 3:ncol(data). ruptures returns segment ends as exclusive
indices, so a segment [a, b) holds rows a, ..., b - 1, i.e. core sizes S = a + 3, ..., b + 2.

The core interval is chosen by the user from these segments (SM Sec. S3.1) and written, in S,
in analyses/coefficient_variation.R and in the figure scripts.

Run from the repository root:  python analyses/core_limits.py
"""

import pandas as pd
import ruptures as rpt
from pathlib import Path

folder = Path("output/inference/")
MIN_S = 3   # core size of row 0 (get_moments_loop.R starts at ranks = 3)

for file_path in sorted(folder.glob("*.csv")):
    df = pd.read_csv(file_path)
    if "MWSS" not in df.columns:
        print(f"{file_path.name}: Skipped (no 'MWSS' column found)")
        continue

    signal = df["MWSS"].to_numpy()

    # Apply PELT algorithm
    model = rpt.Pelt(model="l1", jump=1).fit(signal)
    pen = 0.5
    if file_path.name == "moments_portal_rodents.csv":
        pen = 0.1  # this is to get more than 1 rupture point
    change_points = model.predict(pen=pen)

    print(f"{file_path.name}: change points (row indices) {change_points}")
    print(f"  {'segment':>8} {'rows':>12} {'S interval':>14} {'S midpoint':>11} {'median MWSS':>12}")
    for k, (a, b) in enumerate(zip([0] + change_points[:-1], change_points), start=1):
        s_lo, s_hi = a + MIN_S, b - 1 + MIN_S
        print(f"  {k:>8} {f'{a}-{b - 1}':>12} {f'[{s_lo}, {s_hi}]':>14} "
              f"{(s_lo + s_hi) // 2:>11} {pd.Series(signal[a:b]).median():>12.4f}")
    print()
