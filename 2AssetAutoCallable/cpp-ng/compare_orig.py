#!/usr/bin/env python3
"""Compare ladder_sweep output with the original aadc_ columns of the QuantBench CSVs.
usage: compare_orig.py <sweep.csv> <results dir>"""
import sys, os
import pandas as pd
s = pd.read_csv(sys.argv[1]).drop_duplicates(["engine", "ladder", "smoothing", "n", "point"], keep="last")
cols = ["price", "dPricedVol1", "dPricedVol2", "dPricedCorr", "dPricedSpot1", "dPricedSpot2", "gamma_spot1", "gamma_spot2"]
for (eng, lad, h, n), g in s.groupby(["engine", "ladder", "smoothing", "n"]):
    f = os.path.join(sys.argv[2], f"sensitivity_results_{lad}_run_{h:g}_{n}.csv")
    o = pd.read_csv(f)
    if len(g) < 50:
        continue   # block still running
    g = g.sort_values("point")
    base = o.columns[0]
    xerr = (g["value"].values - o[base].values).__abs__().max() / abs(o[base]).max()
    out = []
    for c in cols:
        a, b = g[c].values, o["aadc_" + c].values
        scale = max(abs(b).max(), 1e-300)
        out.append(f"{c} {abs(a - b).max() / scale:.1e}")
    print(f"{eng} {lad:12s} H={h:<4g} N={n:<8d} x {xerr:.0e} | " + "  ".join(out))
