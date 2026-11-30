#!/bin/bash
# T4b drift check: a0' at the T3 commit (git worktree /tmp/t3wt @4809f45, data symlinked) vs current commit, interleaved in one session with 1 Hz clock/power log; then the current-commit arms.
PY=${PY:-python}; OUT=research/results/exp-003/T4b; mkdir -p $OUT
nvidia-smi --query-gpu=timestamp,clocks.sm,clocks.mem,temperature.gpu,power.draw,clocks_throttle_reasons.active,utilization.gpu --format=csv -l 1 > $OUT/gpu_clocks.csv 2>/dev/null &
LOG=$!
ABS=$(pwd)
run_old() { (cd /tmp/t3wt && $PY experiments/exp-003/t_pipeline.py --packed $ABS/data/chembl36/$1 --label $2 --reps $3 $4 --tune --arms a0 --budgets 1000 --warps-grid 4 --perm cost --out $ABS/$OUT 2>&1 | grep -c '^{'); }
run_new() { $PY experiments/exp-003/t_pipeline.py --packed data/chembl36/$1 --label $2 --reps $3 $4 --tune --arms a0 --budgets 1000 --warps-grid 4 --perm cost --out $OUT 2>&1 | grep -c '^{'; }
for round in 1 2; do
  for P in packed_100k packed256_100k; do
    run_old $P old_${P}_r$round 1+7 --sub100k; run_new $P new_${P}_r$round 1+7 --sub100k
  done
done
for P in packed packed256; do run_old $P old_${P} 1+5 ""; run_new $P new_${P} 1+5 ""; done
ARMS="a0:1000:4,a0p:300:8,b2:300:8,c2:300:8,d2:1000:8"
$PY experiments/exp-003/t_pipeline.py --packed data/chembl36/packed256_100k --label T4b_100k --reps 1+7 --sub100k --t4 $ARMS --perm cost --out $OUT 2>&1 | grep -c '^{'
$PY experiments/exp-003/t_pipeline.py --packed data/chembl36/packed256 --label T4b_full --reps 1+5 --t4 $ARMS --perm cost --out $OUT 2>&1 | grep -c '^{'
kill $LOG
