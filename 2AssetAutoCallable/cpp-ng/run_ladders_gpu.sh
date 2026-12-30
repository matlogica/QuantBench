#!/usr/bin/env bash
# GPU ladder sweep (aadc-ng nvf32) for the accuracy-study CSVs.
# GPU=<index> picks the card; ENGINE overrides nvf32; OUT the result CSV.
set -euo pipefail
BUILD=${BUILD:-build}
GPU=${GPU:-0}
ENGINE=${ENGINE:-nvf32}
OUT=${OUT:-gpu_${ENGINE}.csv}
export CUDA_VISIBLE_DEVICES=$GPU
small=""
for n in 10000 50000 100000 500000 1000000; do
  for h in 0 0.1 0.4 0.8 1.6 2.4 3.5; do small+="$n:$h,"; done
done
# N <= 1M: 2 normal-generator threads; 10M reference: 1 (about 15 GB per set of normals).
nice "$BUILD/ladder_sweep" --engine "$ENGINE" --threads 1 --gen-threads 2 --jobs "${small%,}" --out "$OUT"
nice "$BUILD/ladder_sweep" --engine "$ENGINE" --threads 1 --gen-threads 1 --jobs 10000000:0.8 --out "$OUT"
