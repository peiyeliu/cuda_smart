#!/bin/bash
# exp-007 E&R CPU-only session (use when <worker-2>'s GPU rows are interleaved by a joint driver, call er_cpu_rep.sh from it instead).
# Rotated order over rounds; R1 (single core, ~minutes) every 3rd round only. 1 warm-up round + N rounds.
# usage: er_cpu_session.sh [N=10]  ; submit: jobrunner job run --exp exp-007 --owner <worker-1> --gpus 0 --cpus 22 --mem 8 -- bash experiments/exp-007/er_cpu_session.sh 10
N=${1:-10}; D=experiments/exp-007; TAG=er_session; uptime >> /dev/null
arms=(R3 cpu-c2 cpu-d2)
for r in $(seq 0 $N); do
  order=(); for i in 0 1 2; do order+=(${arms[$(( (i + r) % 3 ))]}); done
  [ $((r % 3)) -eq 1 ] && order+=(R1)     # warm-up round (r=0) has no R1; R1 in rounds 1,4,7,10
  for a in "${order[@]}"; do bash $D/er_cpu_rep.sh $a ${TAG}_r${r} $r; done
done
