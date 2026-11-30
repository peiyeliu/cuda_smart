#!/bin/bash
# H1 final interleaved session (quiet machine required): clocks/power at 1 Hz, host-floor before/after per arm (M=10), H1b arms on the H0 pipeline (100k 1+7, full 1+5),
# end to end with pack->match overlap (ours vs R: a0', d2) and H1a "with preparation" (ours e2e on the 1127 patterns vs nvMolKit lib DFS b4096 build+match), same session.
PY=${PY:-python}; OUT=research/results/exp-004/H1; mkdir -p $OUT
nvidia-smi --query-gpu=timestamp,clocks.sm,clocks.mem,temperature.gpu,power.draw,clocks_throttle_reasons.active,utilization.gpu --format=csv -l 1 > $OUT/gpu_clocks.csv 2>/dev/null &
LOG=$!
T=experiments/exp-003/t_pipeline.py; C=experiments/exp-003/catalog; P100=data/chembl36/packed256_100k; Q100=data/chembl36/packed_100k; PF=data/chembl36/packed256; QF=data/chembl36/packed
H0="--coo --merge 100000 --blobs data/chembl36/blobs"; H0F="--coo --blobs data/chembl36/blobs"
ARMS="a0@128:1000:4,a0:1000:4,a0p@128:300:8,a0p:300:8,a1:100:8,b2:300:8,c2:300:8,d2:1000:8,d2_nofilter:100:8"
# 1) host floor (M=10 catalog, 100k): before (plain pipeline) vs after (H0 pipeline), per arm, interleaved
for round in 1 2; do
  for arm in a0:1000:4 a0p:300:8 a1:100:8 b2:300:8 c2:300:8 d2:1000:8 d2_nofilter:100:8; do
    $PY $T --packed $P100 --sub100k --label floor_before_r$round --reps 1+5 --no-compare --perm cost --catalog $C/msweep/catalog_v2_M10_d0.npz --t4 $arm --out $OUT/floor 2>&1 | grep -c '^{'
    $PY $T --packed $P100 --sub100k --label floor_after_r$round --reps 1+5 --no-compare --perm cost --catalog $C/msweep/catalog_v2_M10_d0.npz $H0 --t4 $arm --out $OUT/floor 2>&1 | grep -c '^{'
  done
done
# 2) H1b main timing on the H0 pipeline
$PY $T --packed $P100 --packed128 $Q100 --sub100k --label H1_100k --reps 1+7 --perm cost $H0 --t4 $ARMS --out $OUT 2>&1 | grep -c '^{'
$PY $T --packed $PF --packed128 $QF --label H1_full --reps 1+5 --perm cost $H0F --t4 $ARMS --out $OUT 2>&1 | grep -c '^{'
# 3) end to end with overlap (pack procs 16 + fallback 16) and H1a with preparation
E2E="--lazy --e2e data/chembl36/chunks --coo --blobs data/chembl36/blobs --perm cost"
$PY $T --packed $P100 --sub100k --label E2E_100k --reps 1+3 --no-compare $E2E --t4 a0:1000:4,d2:1000:8 --out $OUT 2>&1 | grep -c '^{'
$PY $T --packed $P100 --sub100k --label E2E1127_100k --reps 1+3 --no-compare $E2E --catalog $C/catalog_v2_1127.npz --t4 c2:300:8,d2:1000:8 --out $OUT 2>&1 | grep -c '^{'
NV_RES=$OUT/nv $PY experiments/exp-003/nv_rerun.py --mode lib --algo dfs --data sub100k --batch 4096 --repeats 5 --warmup 1 --tag H1a_lib_dfs_100k 2>&1 | tail -1
$PY $T --packed $PF --label E2E_full --reps 1+2 --no-compare $E2E --t4 a0:1000:4,d2:1000:8 --out $OUT 2>&1 | grep -c '^{'
$PY $T --packed $PF --label E2E1127_full --reps 1+2 --no-compare $E2E --catalog $C/catalog_v2_1127.npz --t4 c2:300:8,d2:1000:8 --out $OUT 2>&1 | grep -c '^{'
NV_RES=$OUT/nv $PY experiments/exp-003/nv_rerun.py --mode lib --algo dfs --data full --batch 4096 --repeats 3 --warmup 1 --tag H1a_lib_dfs_full 2>&1 | tail -1
kill $LOG
