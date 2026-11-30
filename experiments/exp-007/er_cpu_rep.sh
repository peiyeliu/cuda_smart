#!/bin/bash
# exp-007 E&R same-session CPU rows: ONE repetition of one arm (the caller interleaves arms, also with <worker-2>'s GPU arms, in one session).
# usage: er_cpu_rep.sh {R3|R1|cpu-c2|cpu-d2} TAG [REPEAT_INDEX]   (REPEAT_INDEX 0 = warm-up, rows flagged by the caller; default 1)
# rows -> research/results/exp-007/ER_session/{er_runs.jsonl (R3,R1: exp-005 er_baseline format) | runs.jsonl (cpu arms: exp-004 cpu_pipeline format, includes exactness vs R3_er GT)}
PY=${PY:-python}; O=research/results/exp-007/ER_session; mkdir -p $O; arm=$1; tag=$2; rep=${3:-1}
case $arm in
  R3) $PY experiments/exp-005/er_baseline.py --mode R3 --procs 22 --reps 0+1 --tag "$tag" --out $O ;;
  R1) $PY experiments/exp-005/er_baseline.py --mode R1 --procs 1 --reps 0+1 --tag "$tag" --out $O ;;
  cpu-c2|cpu-d2) $PY experiments/exp-004/cpu_pipeline.py --er --packed data/er/packed256 --label er --reps 0+1 --procs 22 --arms $arm:22 --catalog data/er/catalog_v2_er.npz --out $O --tag "$tag" ;;
  *) echo "unknown arm $arm"; exit 2 ;;
esac
