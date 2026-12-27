#!/bin/bash
# Rehearsal of the pod procedure on this machine, from a clean export of a commit, with the real file names and small real subsets (the first rows of the real files), not --dry-run:
#   export -> pack (COMMIT) -> unpack -> prepare_data (chembl, er, catalogs, fuzz, zinc, edge) -> make_truth (--cover, --check-selection) -> one cell of every stage from the bundle.
# usage: rehearsal.sh WORK_DIR [--gpu]       env: CS_REH_CHEMBL_GZ (a local copy of the chemreps file), CS_REH_ZINC_GZ, CS_REH_EDGE_PKL, CS_REH_ER_DIR (data/er of an earlier download)
# Without --gpu only the CPU arms run (a timing job of someone else may be using the GPU); with --gpu the GPU arms too.
# R4 needs CS_EXP010_PYTHON (the pinned exp-010 environment); without it the R4 steps are skipped and said so. nvMolKit and ladder arms are skipped explicitly (REH_ALLOW_MISSING).
# Needs network for the pinned CDK files and talus (a few MB). No pod, no upload. Exit code: the first failing step's.
set -u -o pipefail
mkdir -p "$1"; W=$(cd "$1" && pwd); GPU=${2:-}; HERE=$(cd "$(dirname "$0")" && pwd); REPO=$(cd "$HERE/../.." && pwd); PY=${PYTHON:-python}
NM=${REH_MOLS:-30000}; NP=${REH_PATS:-1155}   # all 30,000 rows prepared by the rehearsal and the 1,155-pattern catalog (the nested lists n300..n7605 are all inside it)
step() { echo; echo "=== $*"; }
run() { echo "+ $*"; "$@"; local rc=$?; if [ $rc -ne 0 ]; then echo "STEP FAILED (exit $rc): $*"; exit $rc; fi; }
COMMIT=$(git -C "$REPO" rev-parse HEAD)
step "clean export of $COMMIT, packed with its COMMIT file"
rm -rf "$W/export" "$W/bundle" "$W/code"; mkdir -p "$W/export" "$W/data" "$W/truth" "$W/out"
git -C "$REPO" archive "$COMMIT" | tar -x -C "$W/export"
run $PY "$HERE/transfer.py" pack --src "$W/export" --out "$W/bundle" --commit "$COMMIT"
run $PY "$HERE/transfer.py" pull --from "$W/bundle" --dst "$W/code"
S="$W/code/experiments/runpod_suite"; export CS_COMMIT="" CS_DATA_DIR="$W/data" CS_TRUTH_DIR="$W/truth"; unset CS_COMMIT
export PYTHONPATH="$W/code/python" XDG_CACHE_HOME="${XDG_CACHE_HOME:-$W/cache}"
cd "$W/code"
[ "$(cat COMMIT)" = "$COMMIT" ] || { echo "COMMIT file differs"; exit 1; }
step "data: chembl (first rows of the real chemreps file), er, catalogs, fuzz, zinc (first lines), edge (our pickle)"
MAN="$W/manifest.json"
run $PY "$S/prepare_data.py" --what chembl --dir "$W/data" --manifest "$MAN" --update-manifest --chembl-gz "${CS_REH_CHEMBL_GZ:?}" --limit-rows 30000 --sub-k 3000
[ -n "${CS_REH_ER_DIR:-}" ] && { mkdir -p "$W/data/er"; cp "$CS_REH_ER_DIR/query.smarts" "$CS_REH_ER_DIR/data.smarts" "$W/data/er/"; }
run $PY "$S/prepare_data.py" --what er --dir "$W/data" --manifest "$MAN" --update-manifest
run $PY "$S/prepare_data.py" --what catalogs --dir "$W/data" --manifest "$MAN" --update-manifest
run $PY "$S/prepare_data.py" --what fuzz --dir "$W/data" --manifest "$MAN" --update-manifest
mkdir -p "$W/data/zinc"; zcat "${CS_REH_ZINC_GZ:?}" | head -n 20000 > "$W/data/zinc/zinc10m.smi"
head -n 3000 "$W/data/zinc/zinc10m.smi" > "$W/data/zinc/zinc_audit_1m.smi"   # stands in for the seed-42 sample (make_sample.py needs all 10 M rows; its manifest is checked on the full file)
mkdir -p "$W/data/edge"; run $PY "$S/prepare_data.py" --what edge-convert --dir "$W/data" --manifest "$MAN" --pickle "${CS_REH_EDGE_PKL:?}"
run $PY "$S/prepare_data.py" --what edge --dir "$W/data" --manifest "$MAN" --update-manifest
if [ -n "${CS_EXP010_PYTHON:-}" ]; then
  step "R4 inputs: exp-010 patterns (checked against the committed checksums) and talus, into data/exp010 of the code folder"
  run $PY "$S/prepare_data.py" --what exp010 --dir "$W/data"
  [ "$GPU" = "--gpu" ] && run env MIN_VCPUS=1 MIN_DISK_GB=1 MIN_MEM_GB=1 NEED_EXP010=1 CS_REPO="$W/code" bash "$S/preflight.sh"
fi
step "second pass: the manifest is now complete, an unlisted file is an error and a changed file is an error"
run $PY "$S/prepare_data.py" --what er --dir "$W/data" --manifest "$MAN"
step "ground truth once (CPU), then every cell must be covered by it, and a selection must equal a direct run"
run $PY "$S/make_truth.py" --out "$W/truth" --data-dir "$W/data" --max-mols $NM --max-patterns $NP --part-size 1000
run $PY "$S/make_truth.py" --out "$W/truth" --data-dir "$W/data" --max-mols $NM --max-patterns $NP --cover --check-selection
step "one cell of every stage from the bundle (real file names, stored ground truth, no --dry-run)"
CPUARMS="rdkit_pool,cpu_d2,cpu_c2,rdkit_1t,rdkit_sublib"; ARMS="--arms $CPUARMS"; [ "$GPU" = "--gpu" ] && ARMS="--arms $CPUARMS,gpu_perpair,gpu_perpair0,gpu_countfilter,gpu_trie"
ALLOW=${REH_ALLOW_MISSING:-nvmolkit_*,ladder_*}
CAPS="--max-mols $NM --max-patterns $NP --data-dir $W/data --truth-dir $W/truth --repeats 1 --threads 4"
for SC in R1:chembl100k R2:er R3:size_union1155 R6:rounds_chembl R7:scale_p2 R8:audit_er R8:audit_zinc R8:audit_reproducers R8:audit_fuzz; do
  ST=${SC%%:*}; CE=${SC##*:}
  run $PY "$S/run_stage.py" --stage $ST --out "$W/out/$ST-$CE" --cells $CE $ARMS $CAPS --gpu "${REH_GPU:-A100}"
done
if [ "$GPU" = "--gpu" ]; then
  step "tuning on the seed-1 sample from the stored truth (two arms, one repeat), then a stage that uses the tuned file"
  run $PY "$S/tune.py" --out "$W/out/tuned.json" --gpu A100 --arms gpu_perpair,gpu_countfilter --repeats 1 --data-dir "$W/data" --truth-dir "$W/truth" --max-mols $NM --max-patterns $NP
  run $PY "$S/run_stage.py" --stage R1 --out "$W/out/R1-tuned" --cells chembl100k --arms gpu_perpair,gpu_countfilter --tuned "$W/out/tuned.json" $CAPS --gpu A100
fi
step "full-size check of the exactness comparison (here on the capped truth; on Pod 0 on the full one)"
run $PY "$S/fullsize_check.py" --truth-dir "$W/truth" --data-dir "$W/data" --max-mols $NM --max-patterns $NP --cells R3:size_union1155,R6:rounds_chembl --out "$W/out/fullsize.json"
if [ -n "${CS_EXP010_PYTHON:-}" ]; then
  step "R4: cold_w1a with its CPU arms (all four with --gpu), one other workload (cold_nc), one break-even cell (breakeven_m10), harness through CS_EXP010_PYTHON"
  R4ARMS="h_L_w1a,h_P_w1a,h_CE_d2_w1a,h_L_nc,h_P_nc,h_CE_d2_nc,h_P_m10,h_CE_d2_m10"; [ "$GPU" = "--gpu" ] && R4ARMS="$R4ARMS,h_G_w1a,h_G_nc,h_G_m10"
  run $PY "$S/run_stage.py" --stage R4 --out "$W/out/R4" --cells cold_w1a,cold_nc,breakeven_m10 --arms $R4ARMS ${CAPS/--max-mols $NM/--max-mols ${REH_R4_MOLS:-200}} --gpu A100
else echo "R4 skipped: CS_EXP010_PYTHON is not set"; fi
if [ "$GPU" = "--gpu" ]; then
  step "every GPU pod list of configs/pods.json in its own order, with --pod (small subset): $ALLOW skipped explicitly"
  for POD in ${REH_PODS:-rtx4090 a100 h100_s1 h100_s2}; do
    $PY -c "import json,sys; [print(s, ','.join(c) if c else '-') for s, c in json.load(open('$S/configs/pods.json'))['order'][sys.argv[1]]]" $POD > "$W/out/order_$POD.txt" || exit 1
    while read ST CELLS; do
      case " ${REH_POD_STAGES:-R1 R2 R3 R4 R6 R7 R8} " in *" $ST "*) ;; *) continue;; esac   # REH_POD_STAGES limits the stages (a repeat of one part)
      CARG=""; [ "$CELLS" != "-" ] && CARG="--cells $CELLS"
      PC="$CAPS"; [ "$ST" = "R4" ] && PC=${CAPS/--max-mols $NM/--max-mols ${REH_R4POD_MOLS:-200}}   # the harness arms (medchem, rd_filters) are slow: 200 molecules
      run $PY "$S/run_stage.py" --stage $ST --pod $POD --pod-cap-hours 1000 --pod-start-utc "$(date -u +%Y-%m-%dT%H:%M:%SZ)" $CARG --out "$W/out/pod-$POD-$ST-${CELLS//,/_}" --allow-missing "$ALLOW" $PC
    done < "$W/out/order_$POD.txt"
  done
fi
step "a real run without the stored truth stops with exit 7 and computes nothing"
$PY "$S/run_stage.py" --stage R1 --out "$W/out/notruth" --cells chembl100k --arms cpu_d2 --max-mols $NM --max-patterns $NP --data-dir "$W/data" --truth-dir "$W/empty" --repeats 1 --gpu A100; rc=$?
[ $rc -eq 7 ] || { echo "expected exit 7, got $rc"; exit 1; }
echo; echo "REHEARSAL OK (commit $COMMIT)"
