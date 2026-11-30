#!/usr/bin/env bash
# exp-013 gate and timed session (driver: experiments/exp-007/t_pipeline.py, unchanged; d2-nf = its arm d2_nofilter, kernel mode 7: trie without count filter).
#  gate : jobrunner job run --exp exp-013 --owner <worker-2> --gpus 1 --cpus 22 --mem 24 -- bash experiments/exp-013/run.sh gate
#  timed: same with `timed` (quiet machine)
set -euo pipefail
cd "$(dirname "$0")/../.."
MODE=${1:?gate|timed}; out=${JOB_OUT:?}
PY=${PY:-python}
export NVCC=${NVCC:-nvcc}
n=$(jobrunner jobs | grep -c '\[running\]' || true)
if [ "$MODE" = timed ] && [ "$n" -gt 1 ]; then echo "not quiet: $n running jobs"; jobrunner jobs; exit 1; fi
nvidia-smi --query-gpu=timestamp,clocks.sm,clocks.mem,temperature.gpu,power.draw,memory.used,clocks_throttle_reasons.active,utilization.gpu --format=csv -l 5 > "$out/gpu_clocks.csv" &
S=$!
( while true; do date -u +%FT%TZ; uptime; jobrunner jobs | grep '\[running\]' || true; sleep 300; done ) > "$out/load.log" &
L=$!
trap 'kill $S $L 2>/dev/null || true' EXIT
"$PY" experiments/exp-013/build.py "$out"
ARMS=a0p+grouped:300:8,b2+grouped:300:8,c2+grouped:300:8,d2+grouped:1000:8,d2_nofilter+grouped:1000:8
get() { "$PY" -c "import json,sys;print(json.load(open('data/exp013/sizes.json'))[sys.argv[1]][sys.argv[2]])" "$1" "$2"; }
for scope in 100k full; do for K in 300 600 1155 3000 5000 7605; do
  if [ $scope = 100k ]; then P=data/chembl36/packed256_100k; X="--sub100k --merge 100000"; reps=1+5
  else P=data/chembl36/packed256; X=""; reps=1+3; [ $K = 7605 ] && reps=1+5; fi
  [ $MODE = gate ] && reps=1+0
  echo "== $scope K=$K reps $reps $(date -u +%FT%TZ)"
  timeout -k 30 5400 "$PY" experiments/exp-007/t_pipeline.py --packed $P $X --label ${scope}_K$K --reps $reps --perm cost --coo --blobs data/chembl36/blobs \
     --queries "$(get $K catalog)" --gt "$(get $K gt_$scope)" --pat-mask data/exp013/mask_${scope}_K$K.npy --split-dir grouped="$(get $K split_dir)" \
     --stream --t4 $ARMS --out "$out" > "$out/${scope}_K$K.log" 2>&1 || { tail -30 "$out/${scope}_K$K.log"; echo "FAILED $scope K=$K"; fail=1; }
  grep -E 'split catalog|GPU-unsupported' "$out/${scope}_K$K.log" || true
done; done
"$PY" - "$out/runs.jsonl" <<'P'
import json, sys
R = [json.loads(l) for l in open(sys.argv[1])]
g = {(r["data"], r["kmode"]): r.get("exactness", {}).get("checksum_match") for r in R if r["repeat"] == 0}
bad = sorted(k for k, v in g.items() if v is not True)
print("gate cells %d / 60, failing: %s" % (len(g) - len(bad), bad))
sys.exit(0 if len(g) == 60 and not bad else 1)
P
[ -z "${fail:-}" ]
