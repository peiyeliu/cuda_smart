# E0 notes (<worker-1>, 2026-11-20)
- **Version deviation:** nvMolKit 0.8.0 does not exist (latest = v0.7.0, 2026-10-09; GitHub NVIDIA-BioNeMo/nvMolKit, PyPI, conda-forge). Using 0.7.0.
- Env `cuda-smarts` (python 3.14): `nvmolkit=0.7.0` conda-forge build `py314h6103225_0`, `cuda-version=12.9`, `pytorch-gpu`, RDKit 2026.03.6. Export: conda_env.yml.
- sm_120: the default (CUDA 13.5) conda build has no sm_120 SASS, only PTX; the driver's PTX JIT segfaults (libnvidia-ptxjitcompiler) in hasSubstructMatch. The cuda-version=12.9 build ships sm_120 cubins (`cuobjdump --list-elf` shows 4) and runs natively. No source build needed. Conda only, no system CUDA touched.
- Smoke (900 mols x 4 SMARTS incl. recursive): GSI, DFS, SubstructLibrary all give identical hits [300 600 300 300] = expected.
- Use: <conda>/envs/cuda-smarts/bin/python
