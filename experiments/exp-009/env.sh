# exp-009 runtime environment (source from bash). EXP009_HOME holds oneAPI, the CUDA adapter and SIGMo.
export EXP009_HOME=${EXP009_HOME:-$HOME/exp009}
. $EXP009_HOME/intel/oneapi/setvars.sh >/dev/null 2>&1
export PATH=$EXP009_HOME/env/bin:$PATH
export LD_LIBRARY_PATH=$EXP009_HOME/shim:/usr/lib/wsl/lib:$LD_LIBRARY_PATH:$EXP009_HOME/env/lib
export CUDA_PATH=/usr/local/cuda-12.9
export ONEAPI_DEVICE_SELECTOR=cuda:gpu
