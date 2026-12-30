#!/usr/bin/env python3
"""Render the benchmark CSVs into the markdown tables of PERFORMANCE.md.

usage: render_tables.py <cpu_onepath.csv> <cpu_loop.csv> <gpu_loop.csv> <gpu_compile.csv>
"""
import csv
import sys
from collections import defaultdict


def rows(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def fmt(v, nd=1):
    v = float(v)
    if v >= 100:
        return f"{v:.0f}"
    if v >= 10:
        return f"{v:.1f}"
    if v >= 1:
        return f"{v:.2f}"
    return f"{v:.3f}"


def onepath(path):
    r = rows(path)
    libs = sorted({x["lib"] for x in r})
    out = []
    for n in sorted({int(x["n"]) for x in r}):
        out.append(f"\n**N = {n:,} paths** (ms; record + compile is per tape, once)\n")
        out.append("| threads | " + " | ".join(f"{l} fwd / fwd aad / fwd+rev" for l in libs) + " | ng / 1.x fwd | ng / 1.x fwd+rev |")
        out.append("|---|" + "---|" * len(libs) + "---|---|")
        by = {(x["lib"], int(x["threads"])): x for x in r if int(x["n"]) == n}
        for t in sorted({int(x["threads"]) for x in r}):
            cells, fr, fw = [], {}, {}
            for l in libs:
                x = by.get((l, t))
                if not x:
                    cells.append("–")
                    continue
                cells.append(f"{fmt(x['fwd_nv_ms'])} / {fmt(x['fwd_aad_ms'])} / {fmt(x['fwdrev_aad_ms'])}")
                fr[l] = float(x["fwdrev_aad_ms"])
                fw[l] = float(x["fwd_nv_ms"])
            def ratio(d):
                ng = [v for k, v in d.items() if "ng" in k and "valp" not in k]
                cl = [v for k, v in d.items() if "1.7" in k]
                return f"{ng[0] / cl[0]:.2f}" if ng and cl else "–"
            out.append(f"| {t} | " + " | ".join(cells) + f" | {ratio(fw)} | {ratio(fr)} |")
    rc = defaultdict(dict)
    for x in r:
        rc[x["lib"]] = x
    out.append("\n| library | record nv | compile nv | record aad | compile aad |")
    out.append("|---|---|---|---|---|")
    for l in libs:
        x = rc[l]
        out.append(f"| {l} | {fmt(x['rec_nv_ms'])} | {fmt(x['compile_nv_ms'])} | {fmt(x['rec_aad_ms'])} | {fmt(x['compile_aad_ms'])} |")
    return "\n".join(out)


def err(v):
    v = float(v)
    return "–" if v != v else f"{v:.1e}"


def loop(path, title_engine_order=None):
    r = rows(path)
    out = []
    for mode in sorted({x["mode"] for x in r}):
        for n in sorted({int(x["n"]) for x in r if x["mode"] == mode}):
            sub = [x for x in r if x["mode"] == mode and int(x["n"]) == n]
            out.append(f"\n**{mode}, N = {n:,}** (ms)\n")
            out.append("| engine | threads | fwd (no AAD) | fwd (AAD tape) | fwd+rev (6 greeks) | rel. price err | max rel. greek err | fallbacks |")
            out.append("|---|---|---|---|---|---|---|---|")
            for x in sub:
                out.append(
                    f"| {x['engine']} | {x['threads']} | {fmt(x['fwd_nv_ms'])} | {fmt(x['fwd_aad_ms'])} | "
                    f"{fmt(x['fwdrev_aad_ms'])} | {err(x['rel_price'])} | {err(x['max_rel_greek'])} | {x['declines']} |")
    return "\n".join(out)


def compile_probes(path):
    r = rows(path)
    out = ["| engine | driver cache | compile() nv / aad | first fwd | first fwd+rev | steady fwd |", "|---|---|---|---|---|---|"]
    seen = defaultdict(int)
    for x in r:
        k = x["engine"]
        seen[k] += 1
        cache = "off (cold)" if seen[k] == 1 else "on (warm)"
        out.append(f"| {k} | {cache} | {fmt(x['compile_nv_ms'])} / {fmt(x['compile_aad_ms'])} | {fmt(x['first_fwd_nv_ms'])} | "
                   f"{fmt(x['first_fwdrev_aad_ms'])} | {fmt(x['fwd_nv_ms'])} |")
    return "\n".join(out)


if __name__ == "__main__":
    a = sys.argv[1:]
    print("## one-path\n" + onepath(a[0]))
    print("\n## cpu loop\n" + loop(a[1]))
    print("\n## gpu loop\n" + loop(a[2]))
    print("\n## gpu compile\n" + compile_probes(a[3]))
