#!/usr/bin/env bash
# exp-012 v2 (one job, quiet machine): jobrunner job run --exp exp-012 --owner <worker-2> --gpus 1 --cpus 22 --mem 24 -- bash experiments/exp-012/profile_job.sh [smoke]
# smoke: the edge100k gate only. Full: gate, pack ChEMBL once, ground-truth reference digests, then 1 warm-up + 3 timed repeats (2 more per the > 6% rule).
# Pw (reference only) is not run: the estimate of the job with it exceeds 3 h (plan condition); X2's Pw values are quoted as an earlier session.
set -euo pipefail
cd "$(dirname "$0")/../.."
ROOT=$PWD; out=${JOB_OUT:?}; MODE=${1:-full}
CODE_COMMIT=ed618be09af38a54ed5db15e488e0d4883d67d6f   # last commit before exp-011 touched python/ (exp-010 library code)
PY=${PY:-python}
export NVCC=${NVCC:-nvcc} CUDA_SMARTS_NATIVE=1 PYTHONWARNINGS=ignore
quiet() { n=$(jobrunner jobs | grep -c '\[running\]' || true); [ "$n" -le 1 ] || { echo "not quiet: $n running jobs"; jobrunner jobs; exit 1; }; }
quiet
tmp=$(mktemp -d "${TMPDIR:-/tmp}/exp012.XXXXXX")
( while true; do echo "$(date -u +%FT%TZ) load $(cut -d' ' -f1-3 /proc/loadavg) running $(jobrunner jobs | grep -c '\[running\]')"; sleep 60; done ) > "$out/load.log" &
L=$!
nvidia-smi --query-gpu=timestamp,clocks.sm,temperature.gpu,power.draw,memory.used,clocks_throttle_reasons.active,utilization.gpu --format=csv,nounits -lms 1000 > "$out/gpu_clocks.csv" &
S=$!
trap 'kill $L $S 2>/dev/null || true; rm -rf "$tmp"' EXIT
mkdir -p "$tmp/code"; git archive "$CODE_COMMIT" python csrc experiments/exp-010 | tar -x -C "$tmp/code"
ln -s "$ROOT/data" "$tmp/code/data"; ln -s "$ROOT/research" "$tmp/code/research"
echo "$CODE_COMMIT" > "$out/code_commit.txt"
C=data/exp010/corpus; G=research/results/exp-010
EDGE_REF=$G/exp-010-20261127-064929-jfo0/gate/ref_edge.json
CHEMBL_REF=$G/exp-010-20261126-181328-m1f0/gate/ref_chembl.json
run() { timeout -k 30 5400 "$PY" experiments/exp-012/profile_warm.py "$@" --code "$tmp/code"; }
mem() { "$PY" experiments/exp-012/memwrap.py "$out/memory.jsonl" "$@"; }   # mem <arm> <set> <rep> <command>: run it, record the peak memory of its process tree
echo "== gate: warm path on edge100k, Gw and CEw (cpu-c2)"
mkdir -p "$out/gate"
run pack --corpus "$tmp/edge" --files $C/edge.smi --out "$out/gate"
for arm in Gw CEw; do run run --arm $arm --set policies --corpus "$tmp/edge" --files $C/edge.smi --ref $EDGE_REF --out "$out/gate"; done
run rdref --corpus "$tmp/edge" --files $C/edge.smi --out "$out/gate"      # C1: RDKit reference for 7605 on edge100k; both arms must equal it
for arm in Gw CEw; do run run --arm $arm --set M1155 --corpus "$tmp/edge" --files $C/edge.smi --out "$out/gate"; done
for arm in Gw CEw; do run run --arm $arm --set K7605 --corpus "$tmp/edge" --files $C/edge.smi --ref "$out/gate/ref_K7605_edge.json" --out "$out/gate"; done
cat > "$tmp/same.py" <<'P'
# matrix digests of every run and call of a set must be identical (Gw == CEw)
import json, sys
d = {}
for r in map(json.loads, open(sys.argv[1])):
    if r["set"] in ("M1155", "K7605"):
        d.setdefault(r["set"], {}).setdefault(tuple(r["digests"]), []).append((r["arm"], r["rep"], r["call"]))
for k, v in d.items():
    assert len(v) == 1, "%s: matrix digests differ: %s" % (k, list(v.values()))
print("matrix digests identical in all runs:", sorted(d))
P
"$PY" "$tmp/same.py" "$out/gate/runs.jsonl"
echo "gate passed"
[ "$MODE" = smoke ] && exit 0
echo "== pack full ChEMBL once; ground-truth reference digests (1155)"
run pack --corpus "$tmp/chembl" --files $C/chembl_*.smi --out "$out"
run gtref --corpus "$tmp/chembl" --files $C/chembl_*.smi --out "$out"
one_rep() {   # rep: workload by workload, arms interleaved with alternating order
  local rep=$1 order set arm ref
  case $((rep % 2)) in 0) order="Gw CEw";; 1) order="CEw Gw";; esac
  for set in M1155 policies K7605; do for arm in $order; do
    quiet
    echo "== rep $rep $set $arm $(date -u +%FT%TZ)"
    case $set in policies) ref=(--ref $CHEMBL_REF); calls=1;; M1155) ref=(--ref "$out/ref_M1155.json"); calls=3;; K7605) ref=(); calls=3
      [ $rep = 0 ] && ref=(--hit-checksum);; esac      # C1: checksum in the warm-up repeat, compared with the archived ground truth after the session
    mem $arm $set $rep timeout -k 30 5400 "$PY" experiments/exp-012/profile_warm.py run --arm $arm --set $set --calls $calls --corpus "$tmp/chembl" \
      --files $C/chembl_*.smi --rep $rep "${ref[@]}" --out "$out" --code "$tmp/code"
  done; "$PY" "$tmp/same.py" "$out/runs.jsonl"; done
}
for rep in 0 1 2 3; do one_rep $rep; done
extra=$("$PY" experiments/exp-012/analyze.py "$out" --needs-extra)
echo "6% rule: extra repeats needed: $extra"
if [ "$extra" = yes ]; then one_rep 4; one_rep 5; fi
echo "== 7605 full-ChEMBL checksum against the archived ground truth of job qq0u"
rc=0; run gtsum --corpus "$tmp/chembl" --files $C/chembl_*.smi --out "$out" || rc=1
"$PY" experiments/exp-012/analyze.py "$out"
exit $rc
