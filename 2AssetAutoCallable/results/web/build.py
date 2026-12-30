#!/usr/bin/env python3
"""Build the static results explorer (replaces results_viewer.ipynb).

usage: python3 build.py [--results ..] [--out dist]

Reads ../sensitivity_results_<ladder>_run_<smoothing>_<N>.csv and writes
  dist/index.html            the explorer (no external dependencies)
  dist/data/<ladder>.json    one file per ladder, loaded on demand
  dist/data/index.json       ladders, smoothings, path counts, methods
  dist/site/                 for matlogica.com: data/ without the --site-exclude
                             methods (default: aadc, the AADC 1.x columns), labels
                             "aadc-ng, ..." renamed "AADC, ...", and
                             astro/PhoenixAutocallableExplorer.astro (component),
                             astro/phoenix-autocallable.astro (benchmarks page)
Copy dist/ anywhere static (e.g. an Astro site's public/ folder).

  --preview <site.html>  also write preview/: the page inside the header, footer
                         and stylesheets of a saved matlogica.com page, for review.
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
    ap.add_argument("--preview", help="saved matlogica.com page whose header/footer/CSS wrap the preview")
    ap.add_argument("--site-exclude", default="aadc", help="methods left out of the site build (comma list)")
    ap.add_argument("--site-rename", default="aadc-ng", help="method label prefix replaced in the site build")
    ap.add_argument("--site-name", default="AADC", help="... by this (the product name on matlogica.com)")
    ap.add_argument("--data-url", default="/technology/benchmarks/phoenix-autocallable/data/",
                    help="where the site serves data/ (for the Astro page)")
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

    index = write_data(ladders, os.path.join(a.out, "data"), set())
    write_data(ladders, os.path.join(a.out, "site", "data"), set(filter(None, a.site_exclude.split(","))),
               {k: l.replace(a.site_rename + ", ", a.site_name + ", ") for k, _, l in METHODS})
    shutil.copy(os.path.join(here, "index.html"), os.path.join(a.out, "index.html"))
    write_astro(here, os.path.join(a.out, "site"), a.data_url)
    if a.preview:
        write_preview(here, a.preview, os.path.join(here, "preview"), os.path.join(a.out, "site"))
    size = sum(os.path.getsize(p) for p in glob.glob(os.path.join(a.out, "data", "*.json")))
    print(f"{len(ladders)} ladders, methods {[m['key'] for m in index['methods']]}, data {size / 1e6:.1f} MB -> {a.out}")


def write_data(ladders, d, exclude, labels=None):
    os.makedirs(d, exist_ok=True)
    smooth, paths = set(), set()
    for lad, L in ladders.items():
        out = dict(L, blocks={})
        for k, b in L["blocks"].items():
            h, n = k.split("|")
            smooth.add(float(h))
            paths.add(int(n))
            out["blocks"][k] = {m: v for m, v in b.items() if m not in exclude}
        with open(os.path.join(d, f"{lad}.json"), "w") as f:
            json.dump(out, f, separators=(",", ":"))
    present = {m for L in ladders.values() for b in L["blocks"].values() for m in b} - exclude
    index = {
        "ladders": sorted(ladders, key=lambda s: (s.endswith("-noisy"), s)),
        "smoothings": sorted(smooth),
        "paths": sorted(paths),
        "methods": [{"key": k, "label": (labels or {}).get(k, l)} for k, _, l in METHODS if k in present],
        "metrics": METRICS,
    }
    with open(os.path.join(d, "index.json"), "w") as f:
        json.dump(index, f, separators=(",", ":"))
    return index


def parts(here):
    src = open(os.path.join(here, "index.html")).read()
    style = re.search(r"<style>\n(.*?)</style>", src, re.S).group(1)
    style = style.replace("body { margin: 0; }\n", "")
    app = re.search(r"<!--APP-->\n(.*?)  <!--/APP-->", src, re.S).group(1)
    script = re.search(r"<script>\n(.*?)</script>", src, re.S).group(1)
    body = open(os.path.join(here, "page_body.html")).read()
    return style, app, script, body


def explorer(app, data_url):
    return (f'<div class="viz-root not-prose" id="app" data-skin="site" data-src="{data_url}">\n'
            f'{app}</div>')


def write_astro(here, out, data_url):
    style, app, script, body = parts(here)
    d = os.path.join(out, "astro")
    os.makedirs(d, exist_ok=True)
    comp = ("---\n// Phoenix autocallable results explorer (generated by QuantBench\n"
            "// 2AssetAutoCallable/results/web/build.py; edit the source there, not here).\n"
            "// Data: copy dist/data/ to public/ so that it is served at `dataUrl`.\n"
            f"const {{ dataUrl = \"{data_url}\" }} = Astro.props;\n---\n"
            + explorer(app, "{dataUrl}").replace('data-src="{dataUrl}"', "data-src={dataUrl}")
            + "\n<style is:global>\n" + style + "</style>\n<script is:inline>\n" + script + "</script>\n")
    open(os.path.join(d, "PhoenixAutocallableExplorer.astro"), "w").write(comp)
    page = ("---\n// src/pages/technology/benchmarks/phoenix-autocallable.astro\n"
            "// Adjust the two imports to the site's layout and component paths.\n"
            "import Layout from \"../../../layouts/Layout.astro\";\n"
            "import PhoenixAutocallableExplorer from \"../../../components/PhoenixAutocallableExplorer.astro\";\n---\n"
            "<Layout title=\"Phoenix autocallable: AAD accuracy and GPU speed | MatLogica\" "
            "description=\"Smoothed payoffs, AAD sensitivities and 32-bit GPU execution for a two-asset Phoenix autocallable: an interactive explorer of the full study.\">\n"
            + body.replace("<!--EXPLORER-->", "<PhoenixAutocallableExplorer />") + "</Layout>\n")
    open(os.path.join(d, "phoenix-autocallable.astro"), "w").write(page)


def write_preview(here, site_html, pdir, out):
    style, app, script, body = parts(here)
    site = open(site_html).read()
    head = re.search(r"<head>(.*?)</head>", site, re.S).group(1)
    header = re.search(r'<header class="header".*?</header>', site, re.S).group(0)
    footer = re.search(r"<footer.*?</footer>", site, re.S).group(0)
    scripts = "".join(re.findall(r"<script(?![^>]*application/ld\+json)[^>]*>.*?</script>", site[site.index("</header>"):], re.S))
    links = "".join(re.findall(r'<link rel="stylesheet"[^>]*>', head)) + "".join(re.findall(r'<link href="https://cdn[^>]*>', head))
    absol = lambda t: re.sub(r'(href|src)="/(?!/)', r'\1="https://matlogica.com/', t)
    page = ("<!doctype html><html lang=\"en\"><head><meta charset=\"utf-8\">"
            "<meta name=\"viewport\" content=\"width=device-width\"><meta name=\"robots\" content=\"noindex\">"
            "<title>PREVIEW · Phoenix autocallable | MatLogica</title>" + absol(links)
            + "<style>\n" + style + "</style></head><body>" + absol(header)
            + absol(body).replace("<!--EXPLORER-->", explorer(app, "data/"))
            + absol(footer) + absol(scripts) + "<script>\n" + script + "</script></body></html>\n")
    t = os.path.join(pdir, "technology", "benchmarks", "phoenix-autocallable")
    os.makedirs(t, exist_ok=True)
    open(os.path.join(t, "index.html"), "w").write(page)
    if os.path.islink(os.path.join(t, "data")) or os.path.exists(os.path.join(t, "data")):
        pass
    else:
        os.symlink(os.path.abspath(os.path.join(out, "data")), os.path.join(t, "data"))
    open(os.path.join(pdir, "index.html"), "w").write(
        '<meta http-equiv="refresh" content="0; url=technology/benchmarks/phoenix-autocallable/">')


if __name__ == "__main__":
    main()
