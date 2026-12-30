# Results explorer (static web page)

Interactive replacement for `../results_viewer.ipynb`: values along each ladder,
f32 − f64 differences on the same paths, path-count convergence, and RMS error
against the 10M-path reference, for every method in the CSVs (base and smoothed
bump & revalue, AADC 1.x, aadc-ng CPU f64 / f32 and GPU f32). It includes a table
view, CSV download of the plotted data, light and dark themes, and URLs that
hold the selection, so links can be shared. Plain HTML + JS + SVG, no external
dependencies, no build step beyond the data export.

## Build

```bash
python3 build.py              # reads ../sensitivity_results_*.csv, writes dist/
cd dist && python3 -m http.server 8000   # then open http://localhost:8000
```

`dist/` = `index.html` + `data/index.json` + one `data/<ladder>.json` per ladder
(~1.1 MB each, 12 MB in all, fetched only when that ladder is selected; serve
with gzip and they shrink to about a third). The page must be served over HTTP:
opened from `file://`, the browser refuses the data fetches.

## On an Astro site

**As a standalone page:** copy `dist/` to `public/benchmarks/phoenix-autocallable/`.
It is served unchanged at `/benchmarks/phoenix-autocallable/`.

**Inside the site layout:** copy `dist/data/` to
`public/benchmarks/phoenix-autocallable/data/`, then make a page such as
`src/pages/benchmarks/phoenix-autocallable.astro` that wraps, in your Layout, the
`<style>`, the `<div class="viz-root" id="app" ...>` block and the `<script>` of
`index.html`:
- mark the script `<script is:inline>` so Astro does not bundle it;
- set `data-src="/benchmarks/phoenix-autocallable/data/"` on the `#app` div.

All styles are scoped under `.viz-root`, apart from `body { margin: 0 }`, which
you can drop inside a layout. The theme follows the OS setting, and an
`html[data-theme="light"|"dark"]` attribute from the site overrides it.

## Rebuilding after new results

The CSVs are the source. After a new run: merge it into the CSVs with
`../../cpp-ng/merge_ladders.py`, re-run `build.py`, and copy `dist/` again.
