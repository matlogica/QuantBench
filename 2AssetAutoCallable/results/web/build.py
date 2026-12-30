#!/usr/bin/env python3
"""Build the static results explorer (replaces results_viewer.ipynb).

usage: python3 build.py [--results ..] [--out dist]

Reads ../sensitivity_results_<ladder>_run_<smoothing>_<N>.csv and writes
  dist/index.html            the explorer (no external dependencies)
  dist/data/<ladder>.json    one file per ladder, loaded on demand
  dist/data/index.json       ladders, smoothings, path counts, methods
Copy dist/ anywhere static (e.g. an Astro site's public/ folder).
"""
import argparse
import csv
import glob
import json
import math
import os
import re
import shutil

METHODS = [  # key, column prefix, label
    ("base", "", "Base (bump & revalue)"),
    ("smooth", "smooth_", "Smoothed (bump & revalue)"),
    ("aadc", "aadc_", "AADC 1.x, CPU f64"),
    ("ng_cpu_f64", "ng_cpu_f64_", "aadc-ng, CPU f64"),
    ("ng_cpu_f32", "ng_cpu_f32_", "aadc-ng, CPU f32"),
    ("ng_gpu_f32", "ng_gpu_f32_", "aadc-ng, GPU f32"),
]
METRICS = ["price", "dPricedVol1", "dPricedVol2", "dPricedCorr", "dPricedSpot1", "dPricedSpot2",
           "gamma_spot1", "gamma_spot2", "price_time", "risk_time"]


def num(s):
    if s is None or s == "":
        return None
    v = float(s)
    return None if math.isnan(v) else v


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default=os.path.join(here, ".."))
    ap.add_argument("--out", default=os.path.join(here, "dist"))
    a = ap.parse_args()

    ladders = {}
    for path in sorted(glob.glob(os.path.join(a.results, "sensitivity_results_*_run_*_*.csv"))):
        m = re.search(r"sensitivity_results_(.*)_run_([\d.]+)_(\d+)\.csv$", path)
        lad, h, n = m.group(1), float(m.group(2)), int(m.group(3))
        with open(path) as f:
            rows = list(csv.reader(f))
        head, body = rows[0], rows[1:]
        col = {c: i for i, c in enumerate(head)}
        L = ladders.setdefault(lad, {"ladder": lad, "x": [num(r[0]) for r in body], "blocks": {}})
        blk = {}
        for key, pre, _ in METHODS:
            if pre + "price" not in col:
                continue
            series = {}
            for mt in METRICS:
                c = col.get(pre + mt)
                if c is None:
                    continue
                vals = [num(r[c]) for r in body]
                if any(v is not None for v in vals):
                    series[mt] = vals
            if series:
                blk[key] = series
        L["blocks"][f"{h:g}|{n}"] = blk

    os.makedirs(os.path.join(a.out, "data"), exist_ok=True)
    smooth, paths = set(), set()
    for lad, L in ladders.items():
        for k in L["blocks"]:
            h, n = k.split("|")
            smooth.add(float(h))
            paths.add(int(n))
        with open(os.path.join(a.out, "data", f"{lad}.json"), "w") as f:
            json.dump(L, f, separators=(",", ":"))
    present = sorted({m for L in ladders.values() for b in L["blocks"].values() for m in b})
    index = {
        "ladders": sorted(ladders, key=lambda s: (s.endswith("-noisy"), s)),
        "smoothings": sorted(smooth),
        "paths": sorted(paths),
        "methods": [{"key": k, "label": l} for k, _, l in METHODS if k in present],
        "metrics": METRICS,
    }
    with open(os.path.join(a.out, "data", "index.json"), "w") as f:
        json.dump(index, f, separators=(",", ":"))
    shutil.copy(os.path.join(here, "index.html"), os.path.join(a.out, "index.html"))
    size = sum(os.path.getsize(p) for p in glob.glob(os.path.join(a.out, "data", "*.json")))
    print(f"{len(ladders)} ladders, methods {[m['key'] for m in index['methods']]}, data {size / 1e6:.1f} MB -> {a.out}")


if __name__ == "__main__":
    main()
