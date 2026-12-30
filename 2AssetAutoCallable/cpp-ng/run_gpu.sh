#!/bin/bash
# GPU matrix on ONE GPU ($GPU, default 0): aadc-ng loop blocks, philox and
# mt19937 data, every NVIDIA engine; then cold-compile probes, one fresh
# process per engine, with the driver's PTX cache off and on.
# Check nvidia-smi and announce in #aadc-gpu before running.
set -u
cd "$(dirname "$0")"
R=../results
mkdir -p "$R"
TAG=${TAG:-$(date +%Y%m%d-%H%M)}
NS=${NS:-100000,1000000}
export CUDA_VISIBLE_DEVICES=${GPU:-0}
ENG=ptxf32,ptxf32fast,nvf32,nvf32fast,nvidia-f64
nvidia-smi --query-compute-apps=pid,gpu_uuid,used_memory --format=csv,noheader
echo "start $(date)"
./${BUILD:-build}/autocall_loop --rng philox --rec-n 16 --n $NS --engines cpu,$ENG --threads 16 --reps 7 \
  --csv $R/gpu_loop_$TAG.csv 2>&1 | grep -v "Community\|greeks:"
./${BUILD:-build}/autocall_loop --rng mt --n $NS --engines cpu,$ENG --threads 16 --reps 7 \
  --csv $R/gpu_loop_$TAG.csv 2>&1 | grep -v "Community\|greeks:"
# Cold compile: fresh process per engine; PTX JIT cache disabled, then enabled (2nd run warm).
for E in ${ENG//,/ }; do
  for C in 1 0 0; do
    echo "--- compile probe $E CUDA_CACHE_DISABLE=$C"
    CUDA_CACHE_DISABLE=$C ./${BUILD:-build}/autocall_loop --rng philox --rec-n 16 --n 100000 --engines $E --reps 3 \
      --csv $R/gpu_compile_$TAG.csv 2>&1 | grep -E "^  $E +init"
  done
done
echo "end $(date)"
