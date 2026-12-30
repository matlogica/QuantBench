# Phoenix Autocallable: performance of AADC 1.x vs aadc-ng, f64 vs f32, CPU vs GPU

This page adds performance results to the [accuracy study](../../README.md) of the same product. The model and payoff are unchanged: 2 assets, 96 log-Euler steps over 2 years, 8 quarterly observations, smoothed digitals (`contLess`, H = 0.8), no discounting, market as in the original bench (S&P 500 2095.15, Apple 97.82, vols 20% / 30%, correlation 0.6, r = 1%). AAD gives 6 first-order greeks (2 spots, 2 vols, correlation, rate) from one reverse pass.

Sources: [`../../cpp-ng/`](../../cpp-ng/). Raw results: the CSV files in this folder. Tables are generated from the CSVs by `render_tables.py`.

## Headline (1M paths, ms per valuation, best thread count)

| | price only (forward) | price + 6 greeks (AAD) | precision | normals |
|---|---|---|---|---|
| AADC 1.7.6.18, one-path kernel, AVX2, 48 CPU threads | 32.7 | 37.5 | f64 | pre-generated mt19937 (generation not timed: 4.0 s single thread) |
| aadc-ng, one-path kernel, AVX2, 48 CPU threads | 35.7 | 39.9 | f64 | pre-generated mt19937 (generation not timed) |
| aadc-ng loop block, AVX2 JIT, 48 / 32 CPU threads | 34.1 / 33.6 | 79.4 / 82.9 | f64 / f32 | mt19937 as loop data (generation not timed) |
| aadc-ng loop block, AVX2 JIT, 48 / 32 CPU threads | 91.5 / 63.6 | 172 / 142 | f64 / f32 | Philox generated inside the loop (timed) |
| **aadc-ng loop block, NVIDIA RTX PRO 6000 (Blackwell)** | **0.57** (ptxf32) | **5.5** (nvf32fast) | f32 | Philox on the GPU (timed) |
| aadc-ng loop block, NVIDIA RTX PRO 6000 | 50.5 | 117 | f64 | Philox on the GPU (timed) |

CPU: AMD EPYC 7643, 48 cores / 96 threads, idle during the runs. GPU: one NVIDIA RTX PRO 6000 Blackwell Max-Q Workstation Edition, 96 GB, with an AMD Ryzen 9 9950X3D2 host.

**In short**

- **GPU f32 vs the best 48-core CPU run: about 60× for pricing (0.57 vs 33 ms) and about 7× for pricing + AAD greeks (5.5 vs 37.5 ms).** This includes generating the random numbers on the GPU, which the fastest CPU rows exclude: generating 1M × 192 mt19937 normals on one thread takes 3–5 s, far longer than any of the valuations above.
- **f32 is accurate enough for Monte Carlo.** At the base market and 1M paths the f32 engines differ from the f64 result by at most 3e-7 relative on the price and 7e-5 on the greeks; the Monte Carlo standard error of the price itself is 2.0e-4 relative (0.20 on 997.49). Over the whole accuracy study (all 18,000 ladder points: 10 ladders × 50 points × 7 smoothings × 10k–1M paths plus the 10M reference, same paths in f32 and f64) the f32 difference, relative to the largest value of the ladder, has median 1e-8 (price) and 1e-7–3e-7 (greeks, gammas), 99th percentile ≤ 4e-7 (price) and ≤ 6e-5 (greeks); the largest single differences are 4e-5 (price), 2.4e-3 (dPrice/dCorr) and 6e-3 (gamma, a central difference of AAD deltas at a point where gamma is near zero, at 10k paths). GPU f32 and CPU f32 agree to 2e-7. See [section 5](#5-the-accuracy-study-on-aadc-ng-cpu-f64-cpu-f32-gpu-f32).
- **GPU f64 is slow on this card.** Workstation Blackwell runs f64 at 1/64 of its f32 rate, so f64 on the GPU is only 1.5–1.8× faster than the 48-core CPU on the same Philox loop (50.5 vs 91.5 ms, 117 vs 172 ms), and slower than the CPU fed with pre-generated normals.
- **AADC 1.x vs aadc-ng on the same CPU kernel:** ng records and compiles **7–8× faster** (1.0–1.2 ms vs 8.7–8.8 ms per tape, record + compile). Its AVX2 f64 kernel is **1.5–1.9× slower** on one core, a gap that narrows to 1.06–1.13× at 48 threads, where both become memory-bandwidth bound (they stream 1.5 GB of pre-generated normals per valuation). The gap is reported to the aadc-ng team.
- On the CPU, **generating Philox normals is the main cost**. The loop with pre-generated mt19937 normals is about 3–4× faster per valuation, but only because generating those numbers (3–5 s single-threaded) is not timed. On the GPU, Philox generation is effectively free.

## What is measured

Each valuation: set the 6 market inputs, run the forward pass and read the price. For AAD, seed the price adjoint and run the reverse pass to read 6 greeks. Two tapes are recorded:

- **nv**: inputs marked without derivatives, so a price only
- **aad**: inputs marked for derivatives

"fwd (AAD tape)" is a forward-only replay of the AAD tape. Each figure is the median of 5–7 replays after one warm-up. Times are wall clock in ms for the whole valuation of N paths.

Three ways of running the same model:

1. **One-path kernel** (`classic_onepath.cpp`, `ng_onepath.cpp`). This is the usage pattern of the original benchmark and of AADC 1.x. One path is recorded with its 192 normals as inputs without derivatives. The kernel is compiled for AVX2 (4 × f64 per call) and replayed 4 paths per call on T `std::thread`s, each with its own workspace. Both libraries use the same driver (`onepath_driver.h`), the same mt19937 normals in the original order, and the same lanes and threads.
2. **aadc-ng loop block over data** (`autocall_loop --rng mt`). One `loopReduce` over the same mt19937 normals, passed as data samples. The loop runs on the chosen loop engine: CPU AVX2 JIT split over a thread pool of T threads, or a GPU.
3. **aadc-ng loop block over Philox** (`autocall_loop --rng philox`). The normals are generated inside the loop by the engine, from a counter-based Philox4x32-10 generator, which gives the same numbers on every engine. The tape is recorded with 16 paths and set to N with `setLoopSampleCount`. Recording the full N would evaluate every path on the CPU during recording.

Prices and greeks agree to the 8 decimals printed between AADC 1.x, aadc-ng (one-path and loop) and a plain-double loop on the same mt19937 normals: price 997.47128409 at 100k paths, 997.48579506 at 1M. AAD greeks agree with central finite differences of the plain-double loop to ≤ 2e-5 relative. The "rel. err" columns compare each engine with the f64 CPU loop on the same tape (same normals).

Versions: AADC 1.7.6.18; aadc-ng main-code-gen ae1256e6 (C++ SDK, Community Edition licence). GCC 14.2, Release build.

## 1. AADC 1.x vs aadc-ng, same one-path kernel, AVX2 f64 (EPYC 7643)

**N = 100,000 paths** (ms; record + compile is per tape, once)

| threads | aadc-1.7.6.18 fwd / fwd aad / fwd+rev | aadc-ng-ae1256e6 fwd / fwd aad / fwd+rev | ng / 1.x fwd | ng / 1.x fwd+rev |
|---|---|---|---|---|
| 1 | 39.2 / 43.0 / 70.6 | 74.1 / 76.2 / 110 | 1.89 | 1.56 |
| 8 | 6.37 / 6.69 / 11.9 | 10.2 / 10.1 / 16.0 | 1.60 | 1.35 |
| 16 | 3.93 / 4.20 / 6.68 | 5.59 / 5.75 / 8.79 | 1.42 | 1.32 |
| 32 | 3.68 / 3.26 / 4.10 | 4.25 / 4.09 / 5.64 | 1.16 | 1.38 |
| 48 | 3.48 / 3.59 / 4.32 | 3.92 / 3.93 / 4.90 | 1.12 | 1.13 |

**N = 1,000,000 paths** (ms; record + compile is per tape, once)

| threads | aadc-1.7.6.18 fwd / fwd aad / fwd+rev | aadc-ng-ae1256e6 fwd / fwd aad / fwd+rev | ng / 1.x fwd | ng / 1.x fwd+rev |
|---|---|---|---|---|
| 1 | 391 / 418 / 704 | 706 / 724 / 1077 | 1.81 | 1.53 |
| 8 | 60.7 / 64.2 / 107 | 98.7 / 101 / 157 | 1.63 | 1.47 |
| 16 | 33.9 / 35.6 / 56.2 | 50.8 / 52.4 / 79.3 | 1.50 | 1.41 |
| 32 | 34.1 / 34.3 / 36.5 | 34.5 / 35.3 / 45.9 | 1.01 | 1.26 |
| 48 | 32.7 / 34.3 / 37.5 | 35.7 / 35.4 / 39.9 | 1.09 | 1.06 |

| library | record nv | compile nv | record aad | compile aad |
|---|---|---|---|---|
| aadc-1.7.6.18 | 4.43 | 4.33 | 1.75 | 6.99 |
| aadc-ng-ae1256e6 | 0.777 | 0.409 | 0.465 | 0.581 |


At 1 thread, ng's AVX2 f64 kernel is 1.5–1.9× slower than 1.x. On an Intel Xeon 8280L the gap was 1.35–1.45× on forward, and a profile there shows the difference is inside the JIT-compiled kernel, not in call overhead. Towards 48 threads both become bound by memory bandwidth: they stream 192 normals × 8 bytes × 1M paths = 1.5 GB per valuation, about 45 GB/s, and the ratio falls to 1.06–1.13×.

## 2. aadc-ng loop blocks on the CPU (EPYC 7643): f64 vs f32, pre-generated vs Philox normals

`cpu` is engine 0, the library's own CPU loop. With a thread pool it compiles the loop body for the host's AVX2 f64 JIT, so it matches `x64f64`. At 1 thread without a pool it is the interpreter and is omitted. `x64f32` is the AVX2 single-precision JIT.

**loop-mt, N = 100,000** (ms)

| engine | threads | fwd (no AAD) | fwd (AAD tape) | fwd+rev (6 greeks) | rel. price err | max rel. greek err | fallbacks |
|---|---|---|---|---|---|---|---|
| x64f64 | 1 | 72.7 | 68.9 | 175 | – | – | 0 |
| x64f32 | 1 | 44.6 | 44.8 | 108 | – | – | 0 |
| cpu | 8 | 18.8 | 20.0 | 51.0 | 0.0e+00 | 0.0e+00 | 0 |
| x64f64 | 8 | 18.7 | 19.1 | 49.3 | 0.0e+00 | 0.0e+00 | 0 |
| x64f32 | 8 | 13.9 | 14.2 | 35.3 | 1.7e-08 | 1.0e-06 | 0 |
| cpu | 16 | 8.95 | 9.37 | 23.7 | 0.0e+00 | 0.0e+00 | 0 |
| x64f64 | 16 | 8.95 | 9.30 | 23.6 | 0.0e+00 | 0.0e+00 | 0 |
| x64f32 | 16 | 6.52 | 6.74 | 16.9 | 1.7e-08 | 1.0e-06 | 0 |
| cpu | 32 | 5.71 | 6.23 | 14.1 | 0.0e+00 | 0.0e+00 | 0 |
| x64f64 | 32 | 4.68 | 4.92 | 13.0 | 0.0e+00 | 0.0e+00 | 0 |
| x64f32 | 32 | 3.87 | 4.29 | 9.34 | 1.7e-08 | 1.0e-06 | 0 |
| cpu | 48 | 4.19 | 5.33 | 10.8 | 0.0e+00 | 0.0e+00 | 0 |
| x64f64 | 48 | 4.30 | 4.77 | 9.91 | 0.0e+00 | 0.0e+00 | 0 |
| x64f32 | 48 | 5.11 | 5.21 | 11.2 | 1.7e-08 | 1.0e-06 | 0 |

**loop-mt, N = 1,000,000** (ms)

| engine | threads | fwd (no AAD) | fwd (AAD tape) | fwd+rev (6 greeks) | rel. price err | max rel. greek err | fallbacks |
|---|---|---|---|---|---|---|---|
| x64f64 | 1 | 701 | 692 | 1756 | – | – | 0 |
| x64f32 | 1 | 410 | 410 | 1019 | – | – | 0 |
| cpu | 8 | 142 | 143 | 359 | 0.0e+00 | 0.0e+00 | 0 |
| x64f64 | 8 | 141 | 145 | 399 | 0.0e+00 | 0.0e+00 | 0 |
| x64f32 | 8 | 76.7 | 76.9 | 190 | 1.4e-08 | 4.0e-07 | 0 |
| cpu | 16 | 70.6 | 72.0 | 178 | 0.0e+00 | 0.0e+00 | 0 |
| x64f64 | 16 | 74.5 | 72.8 | 181 | 0.0e+00 | 0.0e+00 | 0 |
| x64f32 | 16 | 60.0 | 62.2 | 152 | 1.4e-08 | 4.0e-07 | 0 |
| cpu | 32 | 41.5 | 46.9 | 118 | 0.0e+00 | 0.0e+00 | 0 |
| x64f64 | 32 | 42.8 | 44.5 | 113 | 0.0e+00 | 0.0e+00 | 0 |
| x64f32 | 32 | 33.6 | 35.5 | 82.9 | 1.4e-08 | 4.0e-07 | 0 |
| cpu | 48 | 34.3 | 34.5 | 80.5 | 0.0e+00 | 0.0e+00 | 0 |
| x64f64 | 48 | 34.1 | 34.4 | 79.4 | 0.0e+00 | 0.0e+00 | 0 |
| x64f32 | 48 | 37.2 | 37.1 | 88.1 | 1.4e-08 | 4.0e-07 | 0 |

**loop-philox, N = 100,000** (ms)

| engine | threads | fwd (no AAD) | fwd (AAD tape) | fwd+rev (6 greeks) | rel. price err | max rel. greek err | fallbacks |
|---|---|---|---|---|---|---|---|
| x64f64 | 1 | 214 | 215 | 467 | – | – | 0 |
| x64f32 | 1 | 127 | 130 | 277 | – | – | 0 |
| cpu | 8 | 37.8 | 37.9 | 82.1 | 0.0e+00 | 0.0e+00 | 0 |
| x64f64 | 8 | 30.5 | 30.3 | 73.3 | 0.0e+00 | 0.0e+00 | 0 |
| x64f32 | 8 | 18.6 | 18.5 | 40.9 | 1.6e-07 | 5.7e-05 | 0 |
| cpu | 16 | 19.2 | 19.2 | 41.2 | 0.0e+00 | 0.0e+00 | 0 |
| x64f64 | 16 | 19.0 | 19.7 | 43.3 | 0.0e+00 | 0.0e+00 | 0 |
| x64f32 | 16 | 13.5 | 13.7 | 30.4 | 1.6e-07 | 5.7e-05 | 0 |
| cpu | 32 | 10.2 | 10.2 | 22.6 | 0.0e+00 | 0.0e+00 | 0 |
| x64f64 | 32 | 10.2 | 10.3 | 22.7 | 0.0e+00 | 0.0e+00 | 0 |
| x64f32 | 32 | 6.37 | 6.45 | 14.4 | 1.6e-07 | 5.7e-05 | 0 |
| cpu | 48 | 11.1 | 11.4 | 24.2 | 0.0e+00 | 0.0e+00 | 0 |
| x64f64 | 48 | 8.88 | 9.21 | 19.3 | 0.0e+00 | 0.0e+00 | 0 |
| x64f32 | 48 | 6.99 | 7.07 | 15.3 | 1.6e-07 | 5.7e-05 | 0 |

**loop-philox, N = 1,000,000** (ms)

| engine | threads | fwd (no AAD) | fwd (AAD tape) | fwd+rev (6 greeks) | rel. price err | max rel. greek err | fallbacks |
|---|---|---|---|---|---|---|---|
| x64f64 | 1 | 2796 | 3248 | 6717 | – | – | 0 |
| x64f32 | 1 | 1719 | 1822 | 3622 | – | – | 0 |
| cpu | 8 | 318 | 328 | 750 | 0.0e+00 | 0.0e+00 | 0 |
| x64f64 | 8 | 324 | 327 | 700 | 0.0e+00 | 0.0e+00 | 0 |
| x64f32 | 8 | 199 | 202 | 442 | 2.0e-08 | 1.5e-05 | 0 |
| cpu | 16 | 194 | 199 | 432 | 0.0e+00 | 0.0e+00 | 0 |
| x64f64 | 16 | 192 | 195 | 426 | 0.0e+00 | 0.0e+00 | 0 |
| x64f32 | 16 | 120 | 128 | 273 | 2.0e-08 | 1.5e-05 | 0 |
| cpu | 32 | 103 | 104 | 233 | 0.0e+00 | 0.0e+00 | 0 |
| x64f64 | 32 | 102 | 104 | 228 | 0.0e+00 | 0.0e+00 | 0 |
| x64f32 | 32 | 63.6 | 64.4 | 142 | 2.0e-08 | 1.5e-05 | 0 |
| cpu | 48 | 79.2 | 85.4 | 192 | 0.0e+00 | 0.0e+00 | 0 |
| x64f64 | 48 | 91.5 | 79.9 | 172 | 0.0e+00 | 0.0e+00 | 0 |
| x64f32 | 48 | 64.2 | 64.8 | 143 | 2.0e-08 | 1.5e-05 | 0 |


f32 is 1.6–1.9× faster than f64 on one core; with many threads the advantage shrinks, as memory or Philox generation dominate. Recording the loop over 1M data samples takes about 20 s, because recording evaluates every path. With Philox, recording takes under 1 ms via `setLoopSampleCount`.

## 3. aadc-ng loop blocks on the GPU (RTX PRO 6000 Blackwell)

Engines: `ptxf32` and `ptxf32fast` (PTX, compiled by the NVIDIA driver), `nvf32` and `nvf32fast` (native SASS emitted by aadc-ng), `nvidia-f64` (native SASS, f64). `cpu` is the 16-thread CPU loop on the GPU host, used as the reference. "Fallbacks" counts replays the GPU declined and the CPU ran instead; it is 0 everywhere.

**loop-mt, N = 100,000** (ms)

| engine | threads | fwd (no AAD) | fwd (AAD tape) | fwd+rev (6 greeks) | rel. price err | max rel. greek err | fallbacks |
|---|---|---|---|---|---|---|---|
| cpu | 16 | 4.26 | 4.42 | 10.3 | 0.0e+00 | 0.0e+00 | 0 |
| ptxf32 | 16 | 0.097 | 0.257 | 0.923 | 1.7e-08 | 1.0e-06 | 0 |
| ptxf32fast | 16 | 0.082 | 0.222 | 0.764 | 3.1e-07 | 1.3e-05 | 0 |
| nvf32 | 16 | 0.223 | 0.222 | 0.868 | 1.7e-08 | 1.0e-06 | 0 |
| nvf32fast | 16 | 0.100 | 0.104 | 0.505 | 3.1e-07 | 1.3e-05 | 0 |
| nvidia-f64 | 16 | 61.1 | 61.1 | 124 | 2.3e-16 | 3.8e-16 | 0 |

**loop-mt, N = 1,000,000** (ms)

| engine | threads | fwd (no AAD) | fwd (AAD tape) | fwd+rev (6 greeks) | rel. price err | max rel. greek err | fallbacks |
|---|---|---|---|---|---|---|---|
| cpu | 16 | 42.3 | 43.0 | 104 | 0.0e+00 | 0.0e+00 | 0 |
| ptxf32 | 16 | 0.571 | 2.36 | 7.24 | 1.4e-08 | 4.0e-07 | 0 |
| ptxf32fast | 16 | 0.515 | 2.57 | 7.32 | 3.1e-07 | 1.1e-05 | 0 |
| nvf32 | 16 | 1.54 | 1.54 | 7.14 | 1.4e-08 | 4.0e-07 | 0 |
| nvf32fast | 16 | 0.587 | 0.663 | 5.46 | 3.1e-07 | 1.1e-05 | 0 |
| nvidia-f64 | 16 | 918 | 926 | 1842 | 0.0e+00 | 1.3e-15 | 0 |

**loop-philox, N = 100,000** (ms)

| engine | threads | fwd (no AAD) | fwd (AAD tape) | fwd+rev (6 greeks) | rel. price err | max rel. greek err | fallbacks |
|---|---|---|---|---|---|---|---|
| cpu | 16 | 8.86 | 8.93 | 19.9 | 0.0e+00 | 0.0e+00 | 0 |
| ptxf32 | 16 | 0.097 | 0.257 | 0.922 | 1.6e-07 | 5.7e-05 | 0 |
| ptxf32fast | 16 | 0.081 | 0.221 | 0.763 | 1.6e-07 | 6.7e-05 | 0 |
| nvf32 | 16 | 0.222 | 0.219 | 0.862 | 1.6e-07 | 5.7e-05 | 0 |
| nvf32fast | 16 | 0.099 | 0.103 | 0.502 | 1.6e-07 | 6.7e-05 | 0 |
| nvidia-f64 | 16 | 6.19 | 6.22 | 14.5 | 2.3e-16 | 1.0e-15 | 0 |

**loop-philox, N = 1,000,000** (ms)

| engine | threads | fwd (no AAD) | fwd (AAD tape) | fwd+rev (6 greeks) | rel. price err | max rel. greek err | fallbacks |
|---|---|---|---|---|---|---|---|
| cpu | 16 | 86.6 | 85.6 | 193 | 0.0e+00 | 0.0e+00 | 0 |
| ptxf32 | 16 | 0.573 | 2.38 | 7.22 | 2.0e-08 | 1.5e-05 | 0 |
| ptxf32fast | 16 | 0.516 | 2.57 | 7.31 | 3.0e-07 | 2.7e-05 | 0 |
| nvf32 | 16 | 1.53 | 1.54 | 7.14 | 2.0e-08 | 1.5e-05 | 0 |
| nvf32fast | 16 | 0.581 | 0.664 | 5.46 | 3.0e-07 | 2.7e-05 | 0 |
| nvidia-f64 | 16 | 50.5 | 50.5 | 117 | 1.1e-16 | 3.0e-16 | 0 |


Notes:

- With mt19937 **data**, the f32 engines upload the 1M × 192 normals once. The first replay costs about 275 ms; after that the timing is the same as with Philox. The f64 engine uploads the data on every replay (918 ms vs 50 ms with Philox). This is reported to the aadc-ng team.
- On `ptxf32` and `ptxf32fast`, a forward-only replay of the AAD tape costs 2.6–5× the no-AAD forward. The SASS engines show no difference. Reported.

## 4. GPU compile time: PTX vs SASS

`compile()` itself returns in 0.3–5 ms for every GPU engine. The kernels are built and loaded on the **first replay**. Each probe below is a fresh process at N = 100k. GPU start-up (context creation, 60–300 ms) is paid first on a dummy tape and is not included. "Driver cache off" sets `CUDA_CACHE_DISABLE=1`. The two following runs show the driver's PTX cache warm.
| engine | driver cache | compile() nv / aad | first fwd | first fwd+rev | steady fwd |
|---|---|---|---|---|---|
| ptxf32 | off (cold) | 0.346 / 0.940 | 241 | 604 | 0.098 |
| ptxf32 | on (warm) | 0.353 / 1.01 | 2.06 | 2.40 | 0.094 |
| ptxf32 | on (warm) | 0.341 / 0.909 | 2.31 | 2.29 | 0.099 |
| ptxf32fast | off (cold) | 0.343 / 0.930 | 233 | 740 | 0.081 |
| ptxf32fast | on (warm) | 0.382 / 1.00 | 2.08 | 2.28 | 0.082 |
| ptxf32fast | on (warm) | 0.395 / 1.02 | 2.14 | 2.27 | 0.081 |
| nvf32 | off (cold) | 0.623 / 1.62 | 144 | 25.7 | 0.220 |
| nvf32 | on (warm) | 0.696 / 1.83 | 5.79 | 4.52 | 0.221 |
| nvf32 | on (warm) | 0.682 / 1.82 | 4.23 | 4.53 | 0.222 |
| nvf32fast | off (cold) | 0.533 / 1.34 | 144 | 24.7 | 0.100 |
| nvf32fast | on (warm) | 0.570 / 1.42 | 2.99 | 3.41 | 0.101 |
| nvf32fast | on (warm) | 0.534 / 1.32 | 2.98 | 3.31 | 0.100 |
| nvidia-f64 | off (cold) | 2.41 / 4.34 | 6.44 | 16.9 | 6.19 |
| nvidia-f64 | on (warm) | 2.69 / 4.44 | 6.42 | 17.0 | 6.18 |
| nvidia-f64 | on (warm) | 2.72 / 4.64 | 6.40 | 16.9 | 6.19 |


- **PTX cold:** 233–241 ms (forward) and 604–740 ms (forward + reverse) of driver JIT on first use. With the driver cache warm it drops to about 2 ms.
- **SASS f32:** 144 ms cold on the first forward, 3–6 ms warm. Part of this engine still goes through the driver's PTX JIT; reported.
- **SASS f64:** 6.4 / 17 ms, independent of the driver cache.

## 5. The accuracy study on aadc-ng: CPU f64, CPU f32, GPU f32

The ladder CSVs of the accuracy study (`../sensitivity_results_*.csv`, 360 files) now carry three more column groups next to the original `aadc_` (AADC 1.x) columns: `ng_cpu_f64_`, `ng_cpu_f32_` and `ng_gpu_f32_`. They repeat the AADC calculation of the original (AAD greeks; gammas as central differences of AAD deltas bumped ±5%; 5 forward + reverse passes per ladder point) with an aadc-ng `loopReduce` over the original std::mt19937 normals passed as data samples. On the `-noisy` ladders the normals of every point (seed 12345 + 17 i) replace the loop's samples with `aadcNG::setLoopSamples`, without recording again. Driver: [`../../cpp-ng/ladder_sweep.cpp`](../../cpp-ng/ladder_sweep.cpp); merge: [`../../cpp-ng/merge_ladders.py`](../../cpp-ng/merge_ladders.py).

- **aadc-ng CPU f64 reproduces AADC 1.x** on all 360 files to the 6 significant digits the original CSVs store (worst relative difference 5e-6, the rounding of the file).
- **f32 vs f64, same paths** (difference relative to the largest absolute value of the ladder, over all 18,000 points):

| | median | 99th percentile | max |
|---|---|---|---|
| price | 1.4e-8 | 4.2e-7 | 4.3e-5 |
| vegas (dPrice/dVol1, dPrice/dVol2) | 6e-8 – 8e-8 | 9e-6 – 1.5e-5 | 5.2e-4 |
| dPrice/dCorr | 3.2e-7 | 6.0e-5 | 2.4e-3 |
| deltas | 1.2e-7 – 2.2e-7 | 1.2e-5 – 3.0e-5 | 1.1e-3 |
| gammas (bumped AAD deltas) | 2.9e-7 | 3.5e-5 – 3.8e-5 | 6.0e-3 |

  CPU f32 (AVX2 JIT) and GPU f32 (RTX PRO 6000, `nvf32`) give the same numbers to 2e-7. The largest differences are single points at 10k–50k paths, where the Monte Carlo error is far larger.
- **Timings in these columns are indicative only.** CPU runs: Intel Xeon Platinum 8280L host shared with other jobs (load average 12–70), 32 threads; the f64 10M block ran on the GPU host's Ryzen 9 9950X3D2, 16 threads. GPU: one RTX PRO 6000, 1 host thread. The controlled timings are the sections above.
- GPU f64 is not in the study: with data samples the f64 engine uploads the 1M × 192 normals at every replay (see section 3), which would take hours for this sweep.

The [results explorer](../web/README.md) (a static web page that replaces `results_viewer.ipynb`) plots all methods, the f32 − f64 difference on the same paths, convergence with the number of paths, and the error against the 10M reference.

## Reproduce

From `2AssetAutoCallable/`:

```bash
cmake -S cpp-ng -B build -G Ninja -DaadcNG_DIR=<aadc-ng SDK>/share/aadcNG/cmake \
      -DAADC_CLASSIC=<AADC 1.x>/aadc          # optional: builds classic_onepath
cmake --build build
BUILD=build TAG=mybox TS=1,8,16,32 cpp-ng/run_cpu.sh     # CPU matrix (no GPU used)
BUILD=build TAG=mybox GPU=0 cpp-ng/run_gpu.sh            # GPU matrix + compile probes
./build/mc_stderr 1000000                                # MC standard error (plain C++)
./build/ladder_sweep --engine x64f64 --threads 32 --out cpu_x64f64.csv   # accuracy-study ladders (also x64f32)
GPU=0 OUT=gpu_nvf32.csv cpp-ng/run_ladders_gpu.sh                       # same on the GPU (nvf32)
python3 cpp-ng/merge_ladders.py results ng_cpu_f64=cpu_x64f64.csv ng_cpu_f32=cpu_x64f32.csv ng_gpu_f32=gpu_nvf32.csv
python3 results/performance/render_tables.py results/performance/cpu_onepath.csv \
        results/performance/cpu_loop.csv results/performance/gpu_loop.csv results/performance/gpu_compile.csv
```

`autocall_loop --engines` accepts `cpu, x64f64, x64f32, ptxf32, ptxf32fast, nvf32, nvf32fast`, or any loop-engine target string such as `nvidia-f64`.
