#!/bin/bash
# exp-015 check 7 (one jobrunner job: --gpus 1 --cpus 8; untimed): clean build from a fresh clone in a new env from environment.yml, then the quick
# paths (README quickstart on CPU and GPU, repro/make_figures.py). run_clean_build.sh <commit> <empty work directory outside the repo>
set -e
REV=$1; W=$2; OUT=$JOB_OUT; CONDA=${CONDA:-$HOME/anaconda3/bin/conda}
unset NVCC CUDA_HOME CUDA_SMARTS_ARM_A_LIB CUDA_SMARTS_CPU_ENGINE_LIB CUDA_SMARTS_NATIVE CUDA_SMARTS_PACKER PYTHONPATH
mkdir -p $W; test -z "$(ls -A $W)"
git clone -q "$(cd "$(git rev-parse --git-common-dir)/.." && pwd)" $W/clone
git -C $W/clone checkout -q --detach $REV; echo "clone at $(git -C $W/clone rev-parse --short HEAD), dirty files: $(git -C $W/clone status --short | wc -l)"
echo "== env $(date '+%T')"; $CONDA env create -q -p $W/env -f $W/clone/environment.yml > $OUT/env_create.log 2>&1
$CONDA list -p $W/env --explicit > $OUT/env_explicit.txt
cd $W/clone
echo "== build $(date '+%T')"
WITH_CUDA=1 CMAKE_ARGS="-DCMAKE_CUDA_ARCHITECTURES=120" $CONDA run -p $W/env --no-capture-output pip install . --no-deps --no-build-isolation > $OUT/pip_install.log 2>&1
$CONDA run -p $W/env --no-capture-output pip check
$CONDA run -p $W/env --no-capture-output python -I -c "import cuda_smarts, os, sys; d = os.path.dirname(cuda_smarts.__file__); print(sys.version.split()[0], d, sorted(os.listdir(d + '/_libs'))); assert d.startswith('$W/env/')"
echo "== quickstart cpu-d2 $(date '+%T')"; $CONDA run -p $W/env --no-capture-output python scripts/quickstart_er.py 2>&1 | tee $OUT/quickstart_cpu.log; grep -q "FP 0  FN 0 .*OK" $OUT/quickstart_cpu.log
echo "== quickstart gpu-d2 $(date '+%T')"; $CONDA run -p $W/env --no-capture-output python scripts/quickstart_er.py --engine gpu-d2 2>&1 | tee $OUT/quickstart_gpu.log; grep -q "FP 0  FN 0 .*OK" $OUT/quickstart_gpu.log
echo "== repro figures $(date '+%T')"; $CONDA run -p $W/env --no-capture-output python repro/make_figures.py --out $OUT/figures 2>&1 | tee $OUT/make_figures.log; test ${PIPESTATUS[0]} = 0; ls $OUT/figures
echo "CHECK 7 PASSED $(date '+%T')"
