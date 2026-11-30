#!/bin/bash
# exp-011 gate G0 (untimed, one jobrunner job: --gpus 1 --cpus 22). run_gate.sh [bytes digests tests micro]
# items 1-4 gate.py bytes; item 5 gate.py digests + pytest tests/ with the Python and the native packer as default; item 6 gate.py micro
PY=${PY:-python}; D=experiments/exp-011; OUT=$JOB_OUT; mkdir -p $OUT/gate; rc=0
export NVCC=${NVCC:-nvcc}
steps=${*:-bytes digests tests micro}
for s in $steps; do
  echo "== $s $(date '+%F %T')"
  case $s in
  bytes|micro) $PY $D/gate.py $s || rc=1 ;;
  digests)
    $PY $D/gate.py digests || rc=1
    $PY $D/gate.py digests --workloads u1155,pains --corpora s100k || rc=1 ;;
  tests)
    for p in python native; do
      echo "-- pytest, default packer $p"
      CUDA_SMARTS_PACKER=$p $PY -m pytest tests -m "gpu or not gpu" -p no:cacheprovider -rs 2>&1 | tee $OUT/gate/pytest_$p.log; [ ${PIPESTATUS[0]} = 0 ] || rc=1
    done ;;
  *) echo "unknown step $s"; rc=2 ;;
  esac
done
echo "== done $(date '+%F %T') rc=$rc"; exit $rc
