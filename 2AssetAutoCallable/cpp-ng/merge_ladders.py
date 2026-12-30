#!/usr/bin/env python3
"""Append aadc-ng ladder_sweep results to the ladder CSVs of the accuracy study.

usage: merge_ladders.py <results dir> prefix=sweep.csv [prefix=sweep.csv ...]
  e.g. merge_ladders.py ../results ng_cpu_f64=cpu_x64f64.csv ng_gpu_f32=gpu_nvf32.csv

Every results/sensitivity_results_<ladder>_run_<smoothing>_<N>.csv keeps its
original columns (base_, smooth_, aadc_ = AADC 1.x) byte for byte; for each
prefix, 10 columns <prefix>_price_time ... <prefix>_gamma_spot2 are added
(or replaced if present). price_time and risk_time are both the wall time of
the 5 forward + reverse passes of one ladder point, as for aadc_. A block the
sweep did not produce (all 50 points) is left empty.
"""
import csv
import glob
import os
import re
import sys

COLS = ["price_time", "risk_time", "price", "dPricedVol1", "dPricedVol2", "dPricedCorr",
        "dPricedSpot1", "dPricedSpot2", "gamma_spot1", "gamma_spot2"]
POINTS = 50


def load(path):
    out = {}
    with open(path) as f:
        for r in csv.DictReader(f):
            k = (r["ladder"], float(r["smoothing"]), int(r["n"]))
            out.setdefault(k, {})[int(r["point"])] = r   # last row of a point wins (reruns)
    return out


def main():
    rdir = sys.argv[1]
    sweeps = []
    for a in sys.argv[2:]:
        p, f = a.split("=", 1)
        sweeps.append((p, load(f)))
    files = sorted(glob.glob(os.path.join(rdir, "sensitivity_results_*_run_*_*.csv")))
    filled = {p: 0 for p, _ in sweeps}
    for path in files:
        m = re.search(r"sensitivity_results_(.*)_run_([\d.]+)_(\d+)\.csv$", path)
        ladder, h, n = m.group(1), float(m.group(2)), int(m.group(3))
        with open(path, newline="") as f:
            text = f.read()
        eol = "\r\n" if "\r\n" in text else "\n"   # keep the file's line ending
        lines = text.splitlines()
        header = lines[0].split(",")
        rows = [l.split(",") for l in lines[1:]]
        assert len(rows) == POINTS, path
        for p, data in sweeps:
            names = [f"{p}_{c}" for c in COLS]
            if names[0] in header:   # replace an earlier merge of the same prefix
                i = header.index(names[0])
                header = header[:i] + header[i + len(COLS):]
                rows = [r[:i] + r[i + len(COLS):] for r in rows]
            header += names
            blk = data.get((ladder, h, n), {})
            ok = len(blk) == POINTS
            filled[p] += ok
            for i, r in enumerate(rows):
                if ok:
                    s = blk[i]
                    x = float(r[0])
                    assert abs(float(s["value"]) - x) <= 1e-5 * abs(x), (path, i, s["value"], r[0])
                    r += [s["time_s"], s["time_s"]] + ["%.10g" % float(s[c]) for c in COLS[2:]]
                else:
                    r += [""] * len(COLS)
        with open(path, "w", newline="") as f:
            f.write(",".join(header) + eol)
            for r in rows:
                f.write(",".join(r) + eol)
    for p, k in filled.items():
        print(f"{p}: {k} / {len(files)} files filled")


if __name__ == "__main__":
    main()
