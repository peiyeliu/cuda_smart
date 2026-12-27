# source: env.sh TAG  (needs POD, ARCH exported; code of bundle TAG on the pod's own disk)
T=${1:?tag}; : "${POD:?}" "${ARCH:?}"
export P=/workspace/pods/$POD L=<pod-home>/$POD
export PATH=$P/env/cs/bin:$P/tools/hfvenv/bin:$PATH
export NVCC=$P/env/cs/bin/nvcc CUDA_SMARTS_CUDA_ARCH=$ARCH
export PYTHONPATH=$L/code_$T/python XDG_CACHE_HOME=$L/cache CONDA_PREFIX=$P/env/cs
export HF_HOME=$P/hf CS_OUT_DIR=$P/out/$T CS_RUN_DIR=$P/run_state CS_COMMIT=$(cat $L/code_$T/COMMIT 2>/dev/null)
export CS_DATA_DIR=$L/data CS_TRUTH_DIR=$L/truth CS_SELECTION_CACHE_DIR=$L/selcache
export CS_NVMOLKIT_0_7_0_PYTHON=$P/env/nv070/bin/python CS_NVMOLKIT_0_8_0_PYTHON=$P/env/nv080/bin/python
export NVCC_APPEND_FLAGS="-ccbin $P/env/cs/bin/x86_64-conda-linux-gnu-g++"
export CC=$P/env/cs/bin/x86_64-conda-linux-gnu-gcc CXX=$P/env/cs/bin/x86_64-conda-linux-gnu-g++
mkdir -p $CS_OUT_DIR $CS_SELECTION_CACHE_DIR $CS_RUN_DIR
