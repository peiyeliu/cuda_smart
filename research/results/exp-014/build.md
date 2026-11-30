# exp-014 build: nvMolKit main@b1158dd (unreleased 0.8.0), env `cs_nvmain`

Result: **built, no source patch**; its substructure tests pass (143/143). Box: 1 day; used about 6 minutes of machine
time (2026-11-29 03:02-03:07 PT, three jobs).

| job | outcome |
|---|---|
| `exp-014-20261129-030152-dujx` | env created; failed because the untracked local source copy is not in a job snapshot |
| `exp-014-20261129-030324-j8f8` | failed: `curand_kernel.h` not found (cuRAND headers are a separate conda package) |
| `exp-014-20261129-030451-vpc1` | build OK after adding `libcurand-dev`; empty `src_diff.patch` |
| `exp-014-20261129-030731-cr24` | `test_substructure.py` + `test_substruct_library.py`: 143 passed; driver smoke test |

Commands: `experiments/exp-014/build.sh`. Source: `$HOME/exp014/nvMolKit`, cloned by hand from
`data/nvmolkit_src_dl/nvMolKit` (`git clone --no-hardlinks`) at `b1158dd35ffba735fbed389548661b17d3c567bd`. Full package list:
`conda_list.txt` and the build log `pip_install.log` in job `...030451-vpc1`.

Versions: `nvmolkit.__version__` 0.8.0; RDKit 2026.03.6 and torch 2.14.1 (cuda129) as in `cuda_smart` (0.7.0), so both
environments share one RDKit ground truth; Python 3.14; CUDA 12.9 (conda `nvcc` 12.9.86), g++ 14.4, CMake 4.5.1,
Boost 1.90.

**Difference from the 0.7.0 package to state with timings:** built with `NVMOLKIT_CUDA_TARGET_MODE=native` (device code
for this GPU, sm_120, only) and `CMAKE_BUILD_TYPE=Release`; the conda-forge 0.7.0 binary was not built by us.
`cuda_smart` was not modified.
