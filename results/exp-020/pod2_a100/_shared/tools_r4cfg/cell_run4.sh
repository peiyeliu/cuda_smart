#!/bin/bash
# usage: cell_run.sh STAGE OUTNAME CELLS [extra run_stage args]   rc4 code, molecule cache ON (CS_NVMK_MOL_CACHE unset), nvidia-smi 1 s log beside the stage
source /workspace/pods/pod2/tools/env4.sh; unset CS_NVMK_MOL_CACHE; export CONDA_PREFIX=$P/env/cs
ST=$1; NM=$2; CELLS=$3; shift 3; O=$CS_OUT_DIR/$NM; mkdir -p $O
nvidia-smi --query-gpu=timestamp,clocks.sm,clocks.mem,temperature.gpu,power.draw,clocks_throttle_reasons.active --format=csv -l 1 > $O/nvidia-smi.csv 2>&1 &
SM=$!
cd $L/code4/experiments/runpod_suite
python $L/code4/experiments/runpod_suite/spend_log.py stage-start --stage $NM --pod <pod> >/dev/null 2>&1
python run_stage.py --stage $ST --pod a100 --out $O --gpu A100 --tuned $CS_OUT_DIR/tuned.json --truth-dir $CS_TRUTH_DIR --data-dir $CS_DATA_DIR --cells $CELLS "$@"; rc=$?
kill $SM; echo "STAGE $NM rc=$rc $(date -u)"; exit $rc
