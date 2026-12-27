#!/bin/bash
source /workspace/pods/pod2/tools/env4.sh; unset CS_NVMK_MOL_CACHE; D=$CS_OUT_DIR/H_test/suite_path; py=$CS_NVMOLKIT_0_8_0_PYTHON; R=$L/code4/experiments/runpod_suite
for api in lib raw; do
 for mc in nocache cache; do
  o=$D/$api-$mc; mkdir -p $o; extra=""; [ $mc = cache ] && extra="--mol-cache $D/molcache --cache-procs 8"
  $py $R/nvmolkit_run.py --smiles $D/edge10k.smi --patterns $D/p.csv --algorithm dfs --batch 16384 --api $api $extra --out $o > $o/log.txt 2>&1; echo $api $mc rc $?
 done
done
