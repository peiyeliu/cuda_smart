#!/bin/bash
# envrec.sh TAG (env POD ARCH; extra text in $ENVREC_HEAD): pod-environment.txt, no secrets, no env dump
T=$1; source /workspace/pods/$POD/tools/env.sh $T; O=$CS_OUT_DIR/pod-environment.txt
{ echo "# pod-environment.txt, $POD, written $(date -u +%FT%TZ); no secrets"; echo "${ENVREC_HEAD:-}"
echo "bundle: $(cat $L/code_$T/COMMIT) MANIFEST sha256 $(sha256sum $P/bundle_$T/MANIFEST.json | cut -d' ' -f1)"
echo "== nvidia-smi"; nvidia-smi; echo "== host nvcc of the image: $(/usr/local/cuda/bin/nvcc --version | tail -n 2 | tr '\n' ' ')"; /usr/local/cuda/bin/compute-sanitizer --version | tail -n 1
echo "== build toolchain (project env): $(which nvcc)"; nvcc --version | tail -n 2; $CXX --version | head -n 1; echo "CUDA_SMARTS_CUDA_ARCH=$CUDA_SMARTS_CUDA_ARCH NVCC_APPEND_FLAGS=$NVCC_APPEND_FLAGS CS_SELECTION_CACHE_DIR=$CS_SELECTION_CACHE_DIR"
echo "== python"; python -V; echo "== os"; head -n 3 /etc/os-release; uname -r; echo "== lscpu"; lscpu | grep -E 'Model name|Socket|Core|Thread|^CPU\(s\)|NUMA node\(s\)'
echo "cgroup cpu.max: $(cat /sys/fs/cgroup/cpu.max)  memory.max: $(cat /sys/fs/cgroup/memory.max)  nproc: $(nproc)"; free -g | head -n 2; echo "== disk"; df -h / /workspace | cat
for e in cs nv070 nv080; do echo "== pip freeze $e"; $P/env/$e/bin/python -m pip freeze 2>/dev/null; done
} > $O 2>&1; wc -l $O
