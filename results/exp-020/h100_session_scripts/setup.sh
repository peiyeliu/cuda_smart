#!/bin/bash
# setup.sh TAG BUNDLE_FOLDER [PREV_TAG] (env: POD ARCH BUCKET)   -- run detached; not during a timed cell
set -u; T=$1; B=$2; PREV=${3:-}; P=/workspace/pods/$POD; L=<pod-home>/$POD
source $P/tools/env.sh $T
hf buckets sync $BUCKET/exp-020/$B $P/bundle_$T 2>&1 | tail -n 1
echo commit $(cat $P/bundle_$T/COMMIT); sha256sum $P/bundle_$T/MANIFEST.json
python $P/bundle_$T/experiments/runpod_suite/transfer.py verify --bundle $P/bundle_$T | tail -n 1
rm -rf $L/code_$T; cp -a $P/bundle_$T $L/code_$T; source $P/tools/env.sh $T
if [ -n "$PREV" ]; then for d in csrc python; do diff -rq $L/code_$PREV/$d $L/code_$T/$d | grep -v pycache; done; echo CSRC_PYTHON_CHECKED_AGAINST_$PREV; fi
source $P/tools/env.sh $T; cd $L/code_$T
bash experiments/runpod_suite/preflight.sh 2>&1 | grep -iE "FAIL|warn|core budget|cache" | head -5
[ "${SKIP_TESTS:-0}" = 1 ] && { echo "tests skipped (SKIP_TESTS=1); build only"; python -c "from cuda_smarts import gpu, cpu; gpu.lib(); print('gpu lib ok')" 2>&1 | tail -n 2; echo DONE_$T; exit 0; }
python -m pytest tests/cpu/test_runpod_suite.py -q -p no:cacheprovider 2>&1 | tail -n 4 | tee $P/out/$T/pytest_runpod_suite_$T.log
echo "expected: only test_pack_writes_its_commit_refuses_dirty_trees_and_the_stage_manifest_carries_it fails"; echo DONE_$T
