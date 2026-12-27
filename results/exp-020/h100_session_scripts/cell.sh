#!/bin/bash
# cell.sh TAG SUB LABEL STAGE CELL ARMS REPEATS [run_stage flags...]   (env: POD ARCH PODKEY; optional LIMIT_BYTES, TIME_LIMIT_S)
T=$1; SUB=$2; LAB=$3; ST=$4; CE=$5; AR=$6; RP=$7; shift 7
source /workspace/pods/$POD/tools/env.sh $T; cd $L/code_$T
D=$CS_OUT_DIR/$SUB; mkdir -p $D; echo "$LAB; code tag $T commit $CS_COMMIT; stage $ST cell $CE arms $AR repeats $RP flags $* time_limit ${TIME_LIMIT_S:-none}" > $D/LABEL.txt
IDLE=$(nvidia-smi --query-gpu=temperature.gpu,clocks_throttle_reasons.active --format=csv,noheader); echo "idle at cell start: $IDLE" >> $D/LABEL.txt
if python3 -c "import sys; r=int('$IDLE'.split(',')[1].strip(),16); sys.exit(0 if r&0x68 else 1)"; then echo "THERMAL BIT AT IDLE: $IDLE, cell not started" >&2; exit 9; fi
nohup bash /workspace/pods/$POD/tools/sampler.sh $D ${LIMIT_BYTES:-120259084288} > $D/sampler.log 2>&1 &
SAMP=$!
nvidia-smi --query-gpu=timestamp,clocks.sm,clocks.mem,temperature.gpu,power.draw,utilization.gpu,clocks_throttle_reasons.active --format=csv -l 1 > $D/gpu_smi.csv 2>&1 &
SMI=$!; sleep 1
python3 /workspace/pods/$POD/tools/watch_flags.py $D/R/results.jsonl > $D/watch.log 2>&1 &
WATCH=$!
TL=(); [ -n "${TIME_LIMIT_S:-}" ] && TL=(--time-limit-s $TIME_LIMIT_S)
python experiments/runpod_suite/run_stage.py --pod $PODKEY --stage $ST --cells $CE --arms $AR --repeats $RP --out $D/R --tuned $P/out/tuned.json --truth-dir $L/truth --data-dir $CS_DATA_DIR "${TL[@]}" "$@"
rc=$?; kill $SMI $WATCH 2>/dev/null; kill $SAMP 2>/dev/null; exit $rc
