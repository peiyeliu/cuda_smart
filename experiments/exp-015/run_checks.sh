#!/bin/bash
# exp-015 release checks 1-4 and 6 (one jobrunner job: --gpus 1 --cpus 22; untimed). run_checks.sh <pre-cleanup git rev>
PY=${PY:-python}; D=experiments/exp-011; OUT=$JOB_OUT; PRE=$1; rc=0
export NVCC=${NVCC:-nvcc}
step() { local name=$1; shift; echo "== $name $(date '+%F %T')"; "$@"; local r=$?; echo "== $name exit $r"; [ $r = 0 ] || rc=1; }
# check 1 (+ 6: tests/gpu/test_unsupported_launch.py): pytest tests/, all markers, both default packers
step check1_tests env JOB_OUT=$OUT/check1 bash $D/run_gate.sh tests
# check 2: exactness of G and CE on edge100k + ChEMBL 100k, 1155-union catalog, against an RDKit-pool ground truth made in this job
step check2_exact env JOB_OUT=$OUT/check2 $PY $D/gate.py digests --workloads u1155 --corpora edge,s100k
# check 3: H6a digests of the five workloads, edge100k + first ChEMBL chunk, against the X0 references: Python packer, then native packer
step check3_python env JOB_OUT=$OUT/check3_python $PY experiments/exp-011/step0_digests.py --out $OUT/check3_python
step check3_native env JOB_OUT=$OUT/check3_native $PY $D/gate.py digests --workloads w1a,w1b,w1b_default,w2,nc --corpora edge,chembl --max-files 1
# check 4: packed bytes against the pre-cleanup build
step check4_bytes $PY experiments/exp-015/check4_bytes.py $PRE $OUT/check4
echo "== done $(date '+%F %T') rc=$rc"; exit $rc
