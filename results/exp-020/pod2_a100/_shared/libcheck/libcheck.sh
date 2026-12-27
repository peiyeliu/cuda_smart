#!/bin/bash
# untimed, pod free: (1) signatures/defaults per nvMolKit version, (2) er and chembl100k seed0: lib default (usePatternFingerprints=True), lib without pattern fingerprints, raw; dfs/16384
source /workspace/pods/pod2/tools/env3.sh; unset CS_NVMK_MOL_CACHE; export CONDA_PREFIX=$P/env/cs
D=$P/out/run1/libcheck; R=$L/code3/experiments/runpod_suite; N=<pod-home>/pod2/r8tools/nvmolkit_run_nofp.py
for v in 0_8_0 0_7_0; do
 py=$(eval echo \$CS_NVMOLKIT_${v}_PYTHON)
 $py - > $D/signatures_$v.txt 2>&1 <<'EOP'
import inspect, nvmolkit
from nvmolkit.substruct_library import SubstructLibrary
from nvmolkit.substructure import SubstructSearchConfig
print('nvmolkit', getattr(nvmolkit, '__version__', '?'), nvmolkit.__file__)
print('SubstructLibrary.__init__', inspect.signature(SubstructLibrary.__init__))
print('getMatches', inspect.signature(SubstructLibrary.getMatches))
print('SubstructSearchConfig', inspect.signature(SubstructSearchConfig.__init__))
print((SubstructLibrary.__doc__ or '')[-900:])
EOP
done
for ds in er:$CS_DATA_DIR/er/molecules.smi:$P/out/run1/proof/in/er616.csv c100k:$CS_DATA_DIR/chembl36/subsample_100k_seed0.smi:$L/code3/experiments/exp-001/catalogs/union.csv; do
 IFS=: read n smi pat <<< "$ds"
 for v in 0_8_0 0_7_0; do
  py=$(eval echo \$CS_NVMOLKIT_${v}_PYTHON)
  for cfg in lib_default:lib:$R/nvmolkit_run.py lib_nofp:lib:$N raw:raw:$R/nvmolkit_run.py; do
   IFS=: read tag api script <<< "$cfg"; o=$D/$n/$v/$tag; mkdir -p $o; t0=$(date +%s)
   $py $script --smiles $smi --patterns $pat --algorithm dfs --batch 16384 --api $api --answered-cache $CS_NVMK_CACHE_DIR/answered --mol-cache $CS_NVMK_CACHE_DIR/mols --cache-procs 25 --out $o > $o/log.txt 2>&1; echo "$n $v $tag rc $? $(( $(date +%s) - t0 )) s"
  done
 done
done
$P/env/cs/bin/python $D/analyse_lib.py $D
echo libcheck done $(date -u)
