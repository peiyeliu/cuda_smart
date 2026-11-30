#!/bin/bash
# exp-006 rule 7 (GPU): the packaged engine (python/cuda_smarts, CMake/_native-built CUDA lib) on the seed-0 100k x 1155 configuration, H1 pipeline settings
# (--coo --merge --blobs, interleaved arms, 1 warm-up + 5 repeats), exactness vs R3_full ground truth; timing compared to research/results/exp-004/H1 (sanity, not a new result).
PY=${PY:-python}; OUT=${JOB_OUT:-research/results/exp-006/rule7}; mkdir -p $OUT
export NVCC=${NVCC:-$(command -v nvcc)}
C=experiments/exp-003/catalog; P100=data/chembl36/packed256_100k; Q100=data/chembl36/packed_100k
H0="--coo --merge 100000 --blobs data/chembl36/blobs"
$PY experiments/exp-006/t_pipeline_pkg.py --packed $P100 --packed128 $Q100 --sub100k --label R7_100k --reps ${REPS:-1+5} --perm cost $H0 --t4 ${ARMS:-a0@128:1000:4,a0:1000:4,b2:300:8,c2:300:8,d2:1000:8} --out $OUT
