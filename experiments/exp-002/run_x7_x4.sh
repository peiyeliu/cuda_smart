#!/bin/bash
# X7 pack cost (100k sub-sample, 1 warmup + 3 timed, procs 1 and 22), then X4 make+rdkit. machine must be quiet.
PY=${PY:-python}
mkdir -p $JOB_OUT/x7
for P in 1 22; do for r in 0 1 2 3; do
  $PY experiments/exp-002/pack_all.py --sub100k --procs $P --out /tmp/x7_pack_$P > /dev/null 2>&1
  $PY -c "import json;d=json.load(open('/tmp/x7_pack_$P/pack_stats.json'));d.update(procs=$P,repeat=$r,warmup=($r==0));print(json.dumps(d))" >> research/results/exp-002/x7_runs.jsonl
done; done
$PY experiments/exp-002/x4_metamorphic.py make
$PY experiments/exp-002/x4_metamorphic.py rdkit
