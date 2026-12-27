#!/bin/bash
# gpu_gate.sh TAG (env POD ARCH PODKEY GPUNAME): two-minute GPU load gate, NOT TIMING.
# Load: R1 chemblfull, gpu_countfilter, 1 + 20 repeats (about 13 s each = 4+ minutes; the gate judges the last 90 s of the load). The 1 s nvidia-smi log (temperature, clocks, power, event reasons) is gpu_smi.csv in out/TAG/gate_load.
# Prints reason counts, maximum temperature, clock range. The pass rule is <coordinator>'s; the script only reports (thermal_samples counts bits 0x08, 0x20, 0x40).
T=$1; source /workspace/pods/$POD/tools/env.sh $T
D=$CS_OUT_DIR/gate_load
bash /workspace/pods/$POD/tools/cell.sh $T gate_load 'NOT TIMING two-minute GPU load gate' R1 chemblfull gpu_countfilter 20 > $CS_OUT_DIR/gate_load.log 2>&1
echo "gate rc=$?"; python3 /workspace/pods/$POD/tools/smi_summary.py $D/gpu_smi.csv | tee $CS_OUT_DIR/gate_load_summary.txt
python3 /workspace/pods/$POD/tools/gate_eval.py $D/gpu_smi.csv $D/R/results.jsonl | tee $CS_OUT_DIR/gate_load_verdict.txt
