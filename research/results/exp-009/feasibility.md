# exp-009 v2 gate log (<worker-2>)

Clock: first download/install command 2026-11-28 22:04:42 PT (hard cap 2.5 worker-days; 1 <worker>-day counted as 8 h here).
Everything lives in `$HOME/exp009/` (no sudo, no system package manager, nothing in existing conda envs).

## G1 — oneAPI + NVIDIA plug-in under $HOME, `sycl-ls` lists the RTX 5090 (box 0.5 day) — PASS (with a substitution)

Time used: 22:04 → 22:11 PT (≈ 7 min).

**Substitution (disclose with any result):** the Codeplay binary plug-in could not be obtained.
- `developer.codeplay.com` / `codeplay.com` do not resolve: authoritative name servers answer REFUSED (checked with the
  local resolver, dns.google and cloudflare-dns, 2026-11-28).
- Intel's DPC++ 2026 release notes: "Starting in 2025.3 release, CUDA* and HIP* adapters for SYCL are no longer
  available in binary packages ... provided in source format together with the SYCL open-source compiler", with build steps
  (clone intel/llvm `v6.3.0`, cmake `unified-runtime` with `-DUR_BUILD_ADAPTER_CUDA=ON`, copy into the compiler's lib dir).
- Used that route: Intel oneAPI DPC++/C++ Compiler **2025.3.3** (not the README's 2025.1 + Codeplay) with the CUDA adapter
  built from source. No third-party mirror of the binary plug-in; no full intel/llvm compiler build.

Commands:
```
curl -O https://registrationcenter-download.intel.com/akdlm/IRC_NAS/7d055984-4f45-4538-96c8-58433f93fb18/intel-dpcpp-cpp-compiler-2025.3.3.17_offline.sh
# sha256 562e3f4fe1f0409bbc818986adaff049e1c129e78f120b9b8f356a48206b1c2b (equals the value in Spack's intel_oneapi_compilers package)
sh ./intel-dpcpp-cpp-compiler-2025.3.3.17_offline.sh -a --silent --cli --eula accept --install-dir $HOME/exp009/intel/oneapi
git clone -b v6.3.0 --depth=1 https://github.com/intel/llvm $HOME/exp009/src/intel-llvm-v6.3.0     # d5f649b706f63b5c74e1929bc95db8de91085560
cmake -S unified-runtime -B $HOME/exp009/build-ur -DCMAKE_BUILD_TYPE=Release -DUR_BUILD_ADAPTER_CUDA=ON \
      -DUR_BUILD_TESTS=OFF -DUR_BUILD_EXAMPLES=OFF -DCUDAToolkit_ROOT=/usr/local/cuda-12.9
cmake --build $HOME/exp009/build-ur -j16 --target ur_adapter_cuda
cp -P $HOME/exp009/build-ur/lib/libur_adapter_cuda.so* $HOME/exp009/intel/oneapi/compiler/2025.3/lib/
ln -s /usr/lib/wsl/lib/libcuda.so.1 $HOME/exp009/shim/libcuda.so
```
Runtime environment (needed by every SIGMo run):
```
. $HOME/exp009/intel/oneapi/setvars.sh
export LD_LIBRARY_PATH=$HOME/exp009/shim:/usr/lib/wsl/lib:$LD_LIBRARY_PATH
export ONEAPI_DEVICE_SELECTOR=cuda:gpu
```
Errors met and their fixes:
1. `[FATAL UMF] dlopen(libcuda.so) failed` → UMF opens the unversioned name; the shim directory points it at the WSL driver
   library (the system also has a non-WSL `libcuda.so` from an Ubuntu package, which is not used).
2. Without a device selector, `urDeviceGetInfo` fails with `CUDA_ERROR_INVALID_DEVICE` in `device.cpp:948` (device UUID
   query) → `ONEAPI_DEVICE_SELECTOR=cuda:gpu` avoids it. Cause not investigated.

Result: `sycl-ls` → `[cuda:gpu] NVIDIA CUDA BACKEND, NVIDIA GeForce RTX 5090 Laptop GPU 12.0 [CUDA 13.5]`; a test
program compiled with `icpx -fsycl -fsycl-targets=nvptx64-nvidia-cuda -Xsycl-target-backend --cuda-path=/usr/local/cuda-12.9`
ran a kernel on the device and returned the right value (`NVIDIA GeForce RTX 5090 Laptop GPU 49`).

<worker-P> Clarification C1 (research/plans/exp-009.md): adapter-only build = the oneAPI route of G1, inside the 0.5-day box.
Commit `d5f649b706f63b5c74e1929bc95db8de91085560` (intel/llvm `v6.3.0`), no patch; build commands above; G1 hours used 0.12 h.

Licence acceptance timing (disclosure): the installer was run with `--eula accept` at 22:08-22:09 PT, before the <coordinator>'s
request to wait for the author's confirmation reached <worker-2>. The author's acceptance was relayed by the <coordinator> afterwards.
The installer also wrote about 1.1 GB to `$HOME/intel` (installer cache and package-manager files).

Licences: Intel End User License Agreement for Developer Tools (Version August 2024) for the
compiler (its benchmark-disclosure restriction applies to pre-release material only); Apache-2.0 with LLVM exceptions for Unified Runtime / intel/llvm; SIGMo Apache-2.0. Nothing redistributed.
Adapter sha256 `cc765396f07bc5d4202e0fb30a011bb77a3463529cc43215340eb34031aae2b7`. Disk used so far 6.8 GB.

## G2 — SIGMo build + sample run (box 0.5 day)
SIGMo commit `b470d3c0c79c8f5f6e9f88284ea5cbdfba435643` (2025-11-25).

Time used: 22:11 -> 22:47 PT (36 min wall, of which about 30 min GPU-queue wait; about 10 min active). **PASS.**
Build (no patch to SIGMo; `git status` clean apart from untracked build and converted data):
```
conda create -p $HOME/exp009/env -c conda-forge --override-channels python=3.12 openmpi=5.0.10 rdkit=2026.03.6 networkx tqdm numpy
. experiments/exp-009/env.sh
cd $HOME/exp009/src/SIGMo && ./1_build.sh -b=SIGMO --sigmo-arch=nvidia_gpu_sm_80
python scripts/smile2graph.py -f SIGMO -o data/SIGMO/data.dat  < data/data.smarts      # as 2_init.sh, without its pip venv
python scripts/smile2graph.py -f SIGMO -o data/SIGMO/query.dat < data/query.smarts
```
- Build passed first time (CUDA 12.9 toolkit; README asks for 12.3 and g++ 11.4, we have g++ 13.3). The binary embeds
  PTX 8.7 for `sm_80`; the driver JIT-compiles it for the sm_120 GPU (**PTX-JIT, must be stated with any number**).
- SIGMo's `data/query.smarts` and `data/data.smarts` are byte-identical to our `data/er/` files (619 queries,
  114,901 molecules).
- Sample run: job `exp-009-20261128-224636-4ric` (14 runs, exit 0). An earlier submission
  (`exp-009-20261128-221448-834x`) failed at start (wrong working directory).
- Observation: the match count depends on the number of refinement steps (Find-First 17,839,984 at i=0 vs 15,907,797
  at i=5).

## G3 — correctness sanity (box 0.25 day)
Subset rules `experiments/exp-009/g3_rules.py`, committed before any SIGMo result: SE (skeleton-expressible) 183 of
619 queries; PEB (pure element/bond graphs) 8. Method (`g3_run.py`): one query per run, Find-First, `-i 5` as in
SIGMo's scripts; count on the GT molecules only (superset test) and on all molecules (equality). One query per run is
needed because SIGMo prints only a total match count.

Jobs:
| job | what | outcome |
|---|---|---|
| `exp-009-20261128-224747-ke5t` | G3 | harness bug (`EXP009_HOME` not exported), no SIGMo run |
| `exp-009-20261129-011024-z4w1` | G3 | all 183 runs crashed: the unmodified binary crashes at exit with `--skip-candidates-analysis` |
| `exp-009-20261129-011816-0r4z` | debug | crash tied to that flag (count printed first; without the flag exit 0, same count) |
| `exp-009-20261129-020946-6kxy` | **G3 (the gate result)** | flag removed; 183 of 183 queries ran, no errors |
| `exp-009-20261129-021334-1c6l` | diagnostic | see below |

### Result: **FAIL** (both criteria)
| subset | queries | SIGMo ⊇ RDKit GT | SIGMo = RDKit GT | RDKit pairs | of these found | SIGMo pairs |
|---|---|---|---|---|---|---|
| SE (superset required) | 183 | **63** | 22 | 1,457,475 | 1,454,678 (2,797 missed) | 9,744,861 |
| PEB (equality required) | 8 | 5 | **3** | 1,443 | 1,440 (3 missed) | 27,106 |

(162 SE and 5 PEB queries have at least one RDKit hit; queries without any count as superset by definition.)

Two separate effects:
1. **Missed hits** (breaks the superset claim; 0.19 % of SE pairs, in 120 of 183 queries). Deterministic across repeats
   and refinement steps, but **dependent on the batch**: for queries 44, 246 and 354 a set of molecules loses a hit
   that neither of its halves loses; query 531 finds 208/208 on its GT-only data file and 205 on the full file.
   Cause **not established**. It may lie in SIGMo or in our toolchain (oneAPI 2025.3.3 instead of 2025.1, adapter from
   source, `sm_80` PTX JIT-compiled on sm_120, CUDA 12.9, g++ 13.3): **we cannot say SIGMo returns wrong answers on
   its documented stack.**
2. **Extra hits** (breaks equality on PEB). They agree with SIGMo ignoring bond types: RDKit counts for the same PEB
   queries with every bond replaced by `~` (`experiments/exp-009/bond_agnostic_check.py`, run by hand outside the job
   runner) are q102 253 (SIGMo 253, RDKit exact 245), q352 335 (317, 185), q354 23,753 (23,670, 148), q421 761 (759,
   633), q508 2,114 (2,107, 232). Reading the code, the join called by `sigmo` tests only atom adjacency (it requires
   non-bonded query pairs to be non-bonded in the molecule) and no bond label; this reading was not tested further.
   The notes' statement "element + bond type labels" therefore does not describe the matcher we ran.

Time used: G3 22:47 -> 02:15 PT = 3 h 28 min wall, **over the 0.25-day (2 h) box in wall time**; most of it was waiting in
the GPU queue behind exp-011 (22:47-01:10, and a quiet-machine hold about 01:20-02:09); active work estimated at under
1 h. The gate fails on its criterion in any case.

Overlap notes: <worker-1> ran short local tests about 01:10-01:13:40 during job `z4w1` (which records no timings).
<worker-2> ran the single-threaded bond-agnostic RDKit check by hand while <worker-1>'s timed job
`exp-011-20261129-021413-6ifx` was starting (02:14:13 to at most 02:14:28); <worker-1> was told.

## Outcome: **NO-GO at G3** (G4 not started; no timing was measured or may be quoted)
Total so far: 22:04 -> 02:15 PT, 4 h 11 min wall (about 0.5 <worker>-day) of the 1.5-day go/no-go limit and 2.5-day cap.
Per plan: no extension; AdaptiveCpp is not tried (it was the fallback for a G1 failure only); no paid run. For the paper
(plan, no-go wording): what was tried and the gate it stopped at, SIGMo's published numbers as an order-of-magnitude
reference with the hardware difference and **no ratio** (the <worker-S> confirms the quotes). Disk used in `$HOME`:
about 7 GB in `~/exp009` plus 1.1 GB in `~/intel` (kept; may be deleted on request). Nothing was posted upstream.
