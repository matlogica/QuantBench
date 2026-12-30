#!/bin/bash
# CPU matrix: AADC 1.x vs aadc-ng, same mt19937 normals, same AVX2 f64, T threads.
# Plus aadc-ng loop blocks (mt19937 data and philox) on the CPU JIT engines.
# No GPU is touched (CUDA_VISIBLE_DEVICES=""). Results: ../results/cpu_*.csv
set -u
cd "$(dirname "$0")"
R=../results
mkdir -p "$R"
TAG=${TAG:-$(date +%Y%m%d-%H%M)}
NS=${NS:-100000,1000000}
TS=${TS:-1,8,16,32}
export CUDA_VISIBLE_DEVICES=""
echo "start $(date)  load: $(cut -d' ' -f1-3 /proc/loadavg)"
./${BUILD:-build}/classic_onepath --n $NS --threads $TS --reps 5 --csv $R/cpu_onepath_$TAG.csv
./${BUILD:-build}/ng_onepath      --n $NS --threads $TS --reps 5 --csv $R/cpu_onepath_$TAG.csv 2>&1 | grep -v Community
for T in ${TS//,/ }; do
  for RNG in mt philox; do
    REC=""; [ $RNG = philox ] && REC="--rec-n 16"
    # engine 0 without a pool is the interpreter (minutes per 1M row): only with T > 1
    ENGS=x64f64,x64f32; [ $T -gt 1 ] && ENGS=cpu,$ENGS
    ./${BUILD:-build}/autocall_loop --rng $RNG $REC --threads $T --n $NS --engines $ENGS --reps 5 \
      --csv $R/cpu_loop_$TAG.csv 2>&1 | grep -v "Community\|greeks:"
  done
done
echo "end $(date)  load: $(cut -d' ' -f1-3 /proc/loadavg)"
