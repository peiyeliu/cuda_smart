#!/bin/bash
source /workspace/pods/pod2/tools/env4.sh; D=$CS_OUT_DIR/H_test/suite_path; py=$CS_NVMOLKIT_0_8_0_PYTHON
for mc in nocache cache; do o=$D/libnofp-$mc; mkdir -p $o; extra=""; [ $mc = cache ] && extra="--mol-cache $D/molcache --cache-procs 8"
 $py $L/r8tools2/nvmolkit_run_nofp.py --smiles $D/edge10k.smi --patterns $D/p.csv --algorithm dfs --batch 16384 --api lib $extra --out $o > $o/log.txt 2>&1; echo libnofp $mc rc $?; done
