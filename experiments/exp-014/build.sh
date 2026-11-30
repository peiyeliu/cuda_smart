#!/usr/bin/env bash
# exp-014 build: new env cs_nvmain + nvMolKit main@b1158dd from the local copy (build fixes only; cuda_smart untouched).
# Run as a jobrunner job. Idempotent: reuses an existing env/source tree.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); repo=$(cd "$here/../.." && pwd)
out=${JOB_OUT:?}; commit=b1158dd35ffba735fbed389548661b17d3c567bd
conda=${CONDA_EXE_PATH:-$HOME/anaconda3/bin/conda}; env=cs_nvmain; py=$HOME/anaconda3/envs/$env/bin/python
work=${EXP014_HOME:-$HOME/exp014}; src=$work/nvMolKit
date -u +%FT%TZ
if [ ! -x "$py" ]; then
  "$conda" create -y -n $env --override-channels -c conda-forge \
    python=3.14 rdkit=2026.03.6 librdkit-dev=2026.03.6 libboost libboost-python libboost-devel libboost-headers libboost-python-devel \
    'pytorch-gpu=2.14.1=cuda129*' numpy eigen 'cmake>=3.30' ninja make scikit-build setuptools wheel pip pytest pandas psutil \
    'gxx_linux-64=14' cuda-nvcc=12.9 cuda-cudart-dev=12.9 cuda-cupti-dev=12.9 cuda-nvtx-dev cuda-version=12.9
fi
# cuRAND headers (src/symmetric_eigensolver.cu) are a separate conda package (found missing by job ...030324-j8f8)
if [ ! -f "$HOME/anaconda3/envs/$env/include/curand_kernel.h" ]; then
  "$conda" install -y -n $env --override-channels -c conda-forge libcurand-dev cuda-version=12.9
fi
date -u +%FT%TZ
"$conda" list -n $env > "$out/conda_list.txt"
if [ ! -d "$src/.git" ]; then mkdir -p "$work"; git clone -q --no-hardlinks "$(readlink -f "$repo/data/nvmolkit_src_dl/nvMolKit")" "$src"; fi
git -C "$src" checkout -q $commit
git -C "$src" status --porcelain | tee "$out/src_status_before.txt"; git -C "$src" log -1 --format='%H %ci %s'
cd "$src"
set +u; eval "$("$conda" shell.bash hook)"; conda activate $env; set -u
nvcc --version | tail -2; cmake --version | head -1; $CXX --version | head -1
NVMOLKIT_CUDA_TARGET_MODE=native CMAKE_BUILD_PARALLEL_LEVEL=${BUILD_JOBS:-12} python -m pip -v install --no-deps --no-build-isolation . > "$out/pip_install.log" 2>&1 \
  || { grep -nE "error|Error" "$out/pip_install.log" | head -30; tail -30 "$out/pip_install.log"; exit 1; }
date -u +%FT%TZ
git status --porcelain | head; git diff > "$out/src_diff.patch"
cd "$out"; python -c "import nvmolkit,rdkit,torch; print('nvmolkit',nvmolkit.__version__,nvmolkit.__file__); print('rdkit',rdkit.__version__,'torch',torch.__version__,torch.cuda.is_available())" | tee "$out/versions.txt"
