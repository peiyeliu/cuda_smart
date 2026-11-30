#!/usr/bin/env bash
# exp-014 (d): timed job on a quiet machine. 1) per nvMolKit version, pick the best documented setting by its own
# matching wall (raw/lib x dfs/gsi x batch 1024..8192, 1 warm-up + 1 repeat); 2) 5 rounds, order rotated, each arm in a
# fresh process with 1 warm-up + 1 timed repeat: nvMolKit 0.7.0, main@b1158dd, our d2 (archived T6 settings).
set -euo pipefail
# every arm has a 900 s limit (a hung arm is recorded or fails the job instead of blocking the queue)
cd "$(dirname "$0")/../.."
export CUDA_SMART_ROOT=$PWD
out=${JOB_OUT:?}
P7=$HOME/anaconda3/envs/cuda_smart/bin/python
PM=$HOME/anaconda3/envs/cs_nvmain/bin/python
n=$(jobrunner jobs | grep -c '\[running\]' || true)
[ "$n" -le 1 ] || { echo "not quiet: $n running jobs"; jobrunner jobs; exit 1; }
( while true; do echo "$(date -u +%FT%TZ) load $(cut -d' ' -f1-3 /proc/loadavg) running $(jobrunner jobs | grep -c '\[running\]')"; sleep 300; done ) > "$out/load.log" &
trap 'kill %1 2>/dev/null || true' EXIT
for v in v070:$P7 main:$PM; do
  name=${v%%:*}; py=${v#*:}
  for mode in lib raw; do for algo in dfs gsi; do for b in 1024 2048 4096 8192; do
    timeout -k 30 900 "$py" experiments/exp-014/nv_time.py "$out/sweep_$name.jsonl" --mode $mode --algo $algo --batch $b --tag ${mode}_${algo}_$b \
      || echo "{\"failed\": \"${mode}_${algo}_$b\", \"rc\": $?}" >> "$out/sweep_${name}_failed.jsonl"
  done; done; done
  "$P7" - "$out" "$name" <<'P'
import json, sys
rows = [json.loads(l) for l in open(f"{sys.argv[1]}/sweep_{sys.argv[2]}.jsonl")]
best = min((r for r in rows if not r["warmup"]), key=lambda r: r["wall_s"])
open(f"{sys.argv[1]}/best_{sys.argv[2]}", "w").write(f"--mode {best['mode']} --algo {best['algo']} --batch {best['batch']}\n")
print("best", sys.argv[2], best["tag"], best["wall_s"])
P
done
d2() { timeout -k 30 900 "$P7" experiments/exp-003/t_pipeline.py --packed data/chembl36/packed256_100k --label "r$1" --reps 1+1 --sub100k \
  --t4 d2:1000:8 --catalog experiments/exp-003/catalog/catalog_v2_1127.npz --pat-mask data/chembl36/gt/supported_ids.npy \
  --perm cost --out "$out/d2" > "$out/d2_r$1.log" 2>&1 || { tail -30 "$out/d2_r$1.log"; exit 1; }; tail -2 "$out/d2_r$1.log" | cut -c1-300; }
for r in 1 2 3 4 5; do
  case $((r % 3)) in 1) order="v070 main d2";; 2) order="main d2 v070";; 0) order="d2 v070 main";; esac
  echo "== round $r: $order $(date -u +%FT%TZ)"
  for arm in $order; do
    case $arm in
      v070) timeout -k 30 900 "$P7" experiments/exp-014/nv_time.py "$out/rounds.jsonl" $(cat "$out/best_v070") --tag v070_r$r ;;
      main) timeout -k 30 900 "$PM" experiments/exp-014/nv_time.py "$out/rounds.jsonl" $(cat "$out/best_main") --tag main_r$r ;;
      d2) d2 $r ;;
    esac
  done
done
