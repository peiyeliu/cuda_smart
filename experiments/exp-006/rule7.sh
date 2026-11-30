#!/bin/bash
# quiet machine needed for the timing; runs the packaged CPU engine with portable and native flags
PY=${PY:-python}
for m in cpu-d2 cpu-c2; do $PY experiments/exp-006/rule7_cpu.py $m 22; CUDA_SMARTS_NATIVE=1 $PY experiments/exp-006/rule7_cpu.py $m 22; done
