#!/bin/bash
# tune_all.sh TAG ARM... (env POD ARCH GPUNAME): tune.py one arm per call (writes per-arm tuned.json), then merge into $P/out/tuned.json. NOT TIMING.
T=$1; shift; source /workspace/pods/$POD/tools/env.sh $T; cd $L/code_$T
for arm in "$@"; do
  d=$CS_OUT_DIR/tune/$arm; mkdir -p $d; s=$(date +%s)
  nvidia-smi --query-gpu=timestamp,clocks.sm,clocks.mem,temperature.gpu,power.draw,utilization.gpu,clocks_throttle_reasons.active --format=csv -l 1 > $d/gpu_smi.csv 2>&1 &
  SMI=$!
  python experiments/runpod_suite/tune.py --out $d/tuned.json --gpu ${GPUNAME:-H100} --data-dir $CS_DATA_DIR --truth-dir $CS_TRUTH_DIR --arms $arm > $d/tune.log 2>&1; rc=$?; kill $SMI 2>/dev/null; echo "$arm rc=$rc $(( $(date +%s)-s )) s: $(tail -n 1 $d/tune.log | cut -c1-200) | smi: $(python3 $(dirname $0)/smi_summary.py $d/gpu_smi.csv)"
done
python - <<'P'
import json,glob,os
d0=os.environ["CS_OUT_DIR"]+"/tune"; t={}; g=None
for f in sorted(glob.glob(d0+"/*/tuned.json")):
    d=json.load(open(f)); t.update(d["tuned"]); g=d
json.dump(dict(gpu=g["gpu"],dataset=g["dataset"],patterns=g["patterns"],dry_run=False,tuned=t),open(os.environ["P"]+"/out/tuned.json","w"),indent=1); print("merged", sorted(t))
P
echo TUNE_DONE
