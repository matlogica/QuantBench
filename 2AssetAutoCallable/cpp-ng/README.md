# Phoenix Autocallable on aadc-ng loop engines (and AADC 1.x for comparison)

Same model and payoff as [`../cpp/2asset_autocall.cpp`](../cpp/2asset_autocall.cpp), templated on the number type so one source records on AADC 1.x (`idouble`) and on aadc-ng (`idoubleNG`), and also runs in plain `double`. Results: [`../results/performance/PERFORMANCE.md`](../results/performance/PERFORMANCE.md).

| file | what it is |
|---|---|
| `autocall_model.h` | model, payoff and the original mt19937 normals, templated on the number type |
| `onepath_driver.h` | the one-path pattern: record one path, replay 4 paths per AVX2 call on T threads |
| `classic_onepath.cpp` | AADC 1.x (`AADCFunctions<__m256d>`) on that pattern |
| `ng_onepath.cpp` | aadc-ng (`compile(BinX64F64)`, AVX2 f64 workspace) on the same pattern |
| `autocall_loop.cpp` | aadc-ng `loopReduce` over Philox or mt19937 data, on any loop engine: CPU AVX2 f64/f32 JIT with a thread pool, or NVIDIA PTX/SASS f32 and SASS f64; with and without AAD; compile and first-replay timing |
| `mc_stderr.cpp` | Monte Carlo standard error of the price (plain C++) |
| `ladder_sweep.cpp` | the accuracy-study ladders (`../results/sensitivity_results_*.csv`) on an aadc-ng loop engine, on the original mt19937 paths |
| `merge_ladders.py`, `compare_orig.py` | append its results to the ladder CSVs as `ng_*` columns; check them against the AADC 1.x columns |
| `run_ladders_gpu.sh` | the GPU ladder sweep (`nvf32`) |
| `run_cpu.sh`, `run_gpu.sh` | the CPU and GPU matrices behind the published tables |

Build (C++17, CMake ≥ 3.16):

```bash
cmake -S . -B build -G Ninja -DaadcNG_DIR=<aadc-ng SDK>/share/aadcNG/cmake \
      -DAADC_CLASSIC=<AADC 1.x package>/aadc     # optional
cmake --build build
./build/autocall_loop --rng philox --rec-n 16 --n 100000,1000000 \
      --engines cpu,x64f64,x64f32,ptxf32,nvf32fast,nvidia-f64 --threads 16 --fd
```
