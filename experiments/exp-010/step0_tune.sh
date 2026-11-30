#!/bin/bash
# exp-010 Step 0.6 + plan C2 / Scope: fix (1) pack tasks per chunk {4,8,16} by our own throughput (arm G), (2) workers of arm P {16,19,22} per workload,
# (3) medchem batch_size {100..2000} by arm L's own throughput, and time medchem's default (batch_size=None) once on 4k. 100k ChEMBL (seed-1 permutation), one chunk.
set -e
PY=${PY:-python}
H="$PY experiments/exp-010/harness_session.py --session step0 --file data/exp010/corpus/perm1_100k.smi --warmup 0 --reps 1 --no-extra-reps --out $JOB_OUT"
head -4000 data/exp010/corpus/perm1_100k.smi > "$JOB_OUT/perm1_4k.smi"
for r in 1 2 3; do
  for k in 4 8 16; do $H --workloads w1a,w1b,w2,nc --arms G --tasks $k --tag _tasks${k}_i$r; done
done
for r in 1 2; do
  for n in 16 19 22; do $H --workloads w1a,w1b,w1b_default,w2,nc --arms P --procs $n --tag _p${n}_i$r; done
done
for b in 100 200 500 1000 2000; do $H --workloads w1a --arms L --l-batch $b --tag _lbatch${b}; done
$PY experiments/exp-010/harness_session.py --session step0 --file "$JOB_OUT/perm1_4k.smi" --warmup 0 --reps 1 --no-extra-reps --out $JOB_OUT --workloads w1a --arms L --tag _ldefault4k
