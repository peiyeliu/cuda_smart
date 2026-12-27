#!/bin/bash
# gates.sh TAG (env POD ARCH): build, full test suite, preflight, compute-sanitizer memcheck, native/fallback tests, long-launch test; NOT TIMING
T=$1; source /workspace/pods/$POD/tools/env.sh $T; cd $L/code_$T; O=$CS_OUT_DIR; mkdir -p $O
export COMPUTE_SANITIZER=/usr/local/cuda/bin/compute-sanitizer
echo "== build $(date -u)"; python -c "from cuda_smarts import gpu, cpu; gpu.lib(); print('gpu lib ok')" 2>&1 | tail -n 3
echo "== preflight"; NVMOLKIT_PYTHONS="0.7.0=$CS_NVMOLKIT_0_7_0_PYTHON 0.8.0=$CS_NVMOLKIT_0_8_0_PYTHON" MIN_DISK_GB=30 MIN_VCPUS=16 bash experiments/runpod_suite/preflight.sh > $O/preflight.log 2>&1; echo "preflight rc $?"; grep -E 'FAIL|warn|core budget|selection|cache' $O/preflight.log | cut -c1-200
echo "== full tests $(date -u)"; CS_SKIP=1 python -m pytest tests --import-mode=importlib -m 'gpu or not gpu' -q -p no:cacheprovider -rsfE 2>&1 | tail -n 14 | cut -c1-250 | tee $O/gate_tests.log
echo "== memcheck $(date -u)"; bash experiments/exp-018/run_memcheck.sh $O/memcheck; echo "memcheck rc $?"
echo "== long launch $(date -u)"; python -m pytest tests/gpu/test_many_launches.py --import-mode=importlib -m 'gpu or not gpu' -q -p no:cacheprovider 2>&1 | tail -n 4 | cut -c1-200 | tee $O/gate_long_launch.log
echo "== GATES_DONE $(date -u)"
