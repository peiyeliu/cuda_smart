#!/bin/bash
PY=${PY:-python}
for d in 0 1 2 3 4; do for M in 10 30 100 300 1000; do
  $PY experiments/exp-001/rdkit_baselines.py --mode R3 --data sub100k --repeats 1 --procs 22 --M $M --draw $d --tag sweep
done; done
