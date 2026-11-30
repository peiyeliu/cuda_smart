#!/bin/bash
# exp-015: PTX of the CUDA matcher at two source states, compared after removing comments and file-name dependent identifiers.
# usage (repo root): ptx_compare.sh <old git rev> <old source path in that rev> [new source path, default csrc/cuda/matcher.cu]
set -e
NVCC=${NVCC:-nvcc}; REV=$1; OLD=$2; NEW=${3:-csrc/cuda/matcher.cu}
T=$(mktemp -d ${TMPDIR:-/tmp}/ptx.XXXXXX); git archive $REV csrc | tar -x -C $T
F="-ptx -gencode arch=compute_120,code=compute_120 --default-stream per-thread -std=c++17"
$NVCC $F $T/$OLD -o $T/old.ptx; $NVCC $F $NEW -o $T/new.ptx
norm() { grep -v -E '^\s*//|^$|^\s*\.file|^\s*\.loc' $1 | sed -E 's/_INTERNAL_[0-9a-f]+_[0-9]+_[A-Za-z0-9_]+_cu_[0-9a-f]+(_[0-9]+)?/_INTERNAL_X/g; s/__nv_static_[0-9]+__[0-9a-f]+_[0-9]+_[A-Za-z0-9_]+_cu_[0-9a-f]+(_[0-9]+)?__/__nv_static_X__/g'; }
norm $T/old.ptx > $T/old.n; norm $T/new.ptx > $T/new.n
echo "old $REV:$OLD  entries $(grep -c '\.entry' $T/old.n)  lines $(wc -l < $T/old.n)  sha256 $(sha256sum < $T/old.n | cut -c1-16)"
echo "new $NEW  entries $(grep -c '\.entry' $T/new.n)  lines $(wc -l < $T/new.n)  sha256 $(sha256sum < $T/new.n | cut -c1-16)"
if cmp -s $T/old.n $T/new.n; then echo "PTX identical"; else echo "PTX differs: $(diff $T/old.n $T/new.n | grep -c '^[<>]') lines; first:"; diff $T/old.n $T/new.n | head -20; echo "kept in $T"; exit 1; fi
rm -r "$T"
