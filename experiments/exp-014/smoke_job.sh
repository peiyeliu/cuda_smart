#!/usr/bin/env bash
# exp-014: nvMolKit's own substructure tests (new build, once) and a smoke test of the (a)-(d) drivers.
set -uo pipefail
cd "$(dirname "$0")/../.."
export CUDA_SMART_ROOT=$PWD
out=${JOB_OUT:?}; src=${EXP014_HOME:-$HOME/exp014}/nvMolKit
PM=$HOME/anaconda3/envs/cs_nvmain/bin/python; P7=$HOME/anaconda3/envs/cuda_smart/bin/python
echo "== nvMolKit substructure tests"; ( cd "$out" && "$PM" -m pytest -p no:cacheprovider --import-mode=importlib -q -o log_cli=false \
  --rootdir "$src/nvmolkit/tests" -c /dev/null "$src/nvmolkit/tests/test_substructure.py" "$src/nvmolkit/tests/test_substruct_library.py" > nv_tests.log 2>&1; echo "pytest rc=$?" ); tail -15 "$out/nv_tests.log"
rc=0
for e in v070:$P7 main:$PM; do n=${e%%:*}; py=${e#*:}
  echo "== timing driver smoke $n"; "$py" experiments/exp-014/nv_time.py "$out/smoke_time.jsonl" --mode lib --algo dfs --batch 4096 --reps 0+1 --tag smoke_$n || rc=1
  echo "== defects smoke $n"; mkdir -p "$out/$n"; "$py" experiments/exp-014/defects.py "$out/$n" --parts abc --limit-chunks 1 > "$out/$n/smoke.log" 2>&1 || rc=1; grep -E "chunk|tally|FP|rc " "$out/$n/smoke.log" | cut -c1-250 | head -30; tail -5 "$out/$n/smoke.log" | cut -c1-300
done
echo "== d2 smoke"; "$P7" experiments/exp-003/t_pipeline.py --packed data/chembl36/packed256_100k --label smoke --reps 1+1 --sub100k --t4 d2:1000:8 --catalog experiments/exp-003/catalog/catalog_v2_1127.npz --pat-mask data/chembl36/gt/supported_ids.npy --perm cost --out "$out/d2" 2>&1 | tail -3 | cut -c1-600 || rc=1
exit $rc
