#!/usr/bin/env bash
# exp-008 v2 "lite": one GPU: build, tests, exactness gate, matching-stage session, end-to-end session, package. One command, no login to anything:
#     bash run_validation.sh --vcpus N        (N = the vCPU number on the provider's pod page)
# Needs: Linux x86-64, NVIDIA driver, CUDA toolkit >= 12.4 (nvcc; >= 12.8 for sm_120), a system g++ and make, curl, tar, bzip2, internet access to
# micro.mamba.pm, conda.anaconda.org, pypi.org and github.com (public downloads only). Hard time limit 3 h (LIMIT_S); results are packaged in any case.
set -uo pipefail
ROOT=$(cd "$(dirname "$0")" && pwd); cd "$ROOT"
VCPUS=
case "${1:-}" in --vcpus) VCPUS=${2:-};; --vcpus=*) VCPUS=${1#--vcpus=};; esac
case $VCPUS in ''|*[!0-9]*|0) echo "usage: bash run_validation.sh --vcpus N   (N = the vCPU number on the pod page)"; exit 2;; esac
export VCPUS
LIMIT_S=${LIMIT_S:-10800}; T0=$(date +%s)
STAMP=$(date -u +%Y%m%dT%H%M%SZ); OUT=$ROOT/results/$STAMP; mkdir -p "$OUT"
exec 3>&1
exec > >(tee -a "$OUT/run.log") 2>&1
STATUS=$OUT/steps.tsv; : > "$STATUS"; FINAL=incomplete
left() { echo $(( LIMIT_S - ($(date +%s) - T0) )); }

package() {
  trap - EXIT INT TERM
  echo "== S6 package ($FINAL) $(date -u +%FT%TZ)"
  { echo "final=$FINAL"; echo "seconds_total=$(( $(date +%s) - T0 ))"; echo "bundle_commit=$(cat BUNDLE_COMMIT)"; echo "arch=${ARCH:-unknown}"; cat "$OUT/cpu_allocation.txt" 2>/dev/null; echo "threads_and_procs_used=${NCPU:-unknown}"; echo "match_fallback_procs=${FBPROCS:-unknown}"; echo "calibration=${CALIB:-not run}"
    echo "env_CUDA_SMARTS_CUDA_ARCH=${CUDA_SMARTS_CUDA_ARCH:-unset}"; echo "env_CUDA_SMARTS_NATIVE=${CUDA_SMARTS_NATIVE:-unset}"; echo "env_XDG_CACHE_HOME=${XDG_CACHE_HOME:-unset}"
    echo "env_PYTHONWARNINGS=${PYTHONWARNINGS:-unset}"; echo "env_CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-unset}"; echo "env_NVCC=${NVCC:-unset}"; } > "$OUT/manifest.txt"
  [ -x conda_env/bin/python ] && conda_env/bin/python -c 'import json,os,sys; o=sys.argv[1]; kv=dict(l.strip().split("=",1) for l in open(o+"/cpu_allocation.txt") if "=" in l); c=o+"/calibration.json"; json.dump(dict(cpu_allocation=kv, calibration=json.load(open(c)) if os.path.exists(c) else None), open(o+"/metrics.json","w"), indent=1)' "$OUT"
  [ -x conda_env/bin/python ] && conda_env/bin/python -m pip freeze > "$OUT/pip_freeze.txt" 2>/dev/null
  [ -x bin_mm/micromamba ] && bin_mm/micromamba list -p conda_env > "$OUT/conda_list.txt" 2>/dev/null
  cp SHA256SUMS BUNDLE_COMMIT "$OUT/" 2>/dev/null
  echo "final status: $FINAL"
  exec >&3 2>&1; sleep 2          # stop writing run.log before it is scrubbed and checksummed
  # remove the instance's host name and any IPv4 address from the text outputs
  H=$(hostname)
  grep -rIl . "$OUT" 2>/dev/null | while read -r f; do
    [ -n "$H" ] && sed -i "s/\b$H\b/POD/g" "$f"
    case $f in */pip_freeze.txt|*/conda_list.txt) ;; *) sed -i -E 's/\b((25[0-5]|2[0-4][0-9]|1?[0-9]?[0-9])\.){3}(25[0-5]|2[0-4][0-9]|1?[0-9]?[0-9])\b/IP/g' "$f";; esac
  done
  ( cd "$OUT" && find . -type f ! -name OUTPUT_SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > OUTPUT_SHA256SUMS )
  TAR=$ROOT/cuda_smart_cloud_results_$STAMP.tar.gz
  tar -czf "$TAR" -C "$ROOT/results" "$STAMP"
  echo; echo "DOWNLOAD THIS FILE: $TAR"; sha256sum "$TAR" | tee "$TAR.sha256"
  echo "final status: $FINAL"; echo "Download the file, check the SHA-256, then TERMINATE the pod immediately."
}
trap package EXIT
trap 'FINAL=interrupted; exit 130' INT TERM

step() {   # step <name> <command...>: run under the remaining time budget, record status and seconds; returns the command's status
  local name=$1; shift; local s=$(date +%s) l=$(left)
  echo; echo "== $name  $(date -u +%FT%TZ)  (time left ${l} s)"
  if [ "$l" -le 60 ]; then echo "time limit reached before $name"; printf '%s\tskipped\t0\n' "$name" >> "$STATUS"; return 124; fi
  timeout -k 30 "$l" bash -c 'set -euo pipefail; '"$*" 2>&1 | tee "$OUT/$name.log"
  local rc=${PIPESTATUS[0]}
  printf '%s\t%s\t%s\n' "$name" "$rc" "$(( $(date +%s) - s ))" >> "$STATUS"
  echo "== $name done: exit $rc, step $(( $(date +%s) - s )) s, elapsed since start $(( $(date +%s) - T0 )) s"; return "$rc"
}
must() { step "$@" || { FINAL="failed at $1"; exit 1; }; }

NVCC=${NVCC:-$( [ -x /usr/local/cuda/bin/nvcc ] && echo /usr/local/cuda/bin/nvcc || command -v nvcc )}
[ -x "$NVCC" ] || { FINAL="no nvcc"; echo "nvcc not found; set NVCC=/path/to/nvcc"; exit 1; }
ARCH=$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader -i 0 | tr -d '. ')
export OUT ROOT NVCC ARCH
# threads and processes = the CPUs this process may really use (cgroup quota, affinity), not the host's CPU count
bash experiments/exp-008/cloud/cpus.sh > "$OUT/cpu_allocation.txt" || { FINAL="could not determine the usable cores"; exit 1; }
NCPU=$(sed -n 's/^cpus=//p' "$OUT/cpu_allocation.txt"); CPUSRC=$(sed -n 's/^cpus_source=//p' "$OUT/cpu_allocation.txt"); FBPROCS=$(( NCPU < 16 ? NCPU : 16 ))
export NCPU FBPROCS
# the GPU library is built for this device's architecture; CPU libraries as in the research timings (-march=native); a fresh build cache
export CUDA_SMARTS_CUDA_ARCH=sm_$ARCH CUDA_SMARTS_NATIVE=1 XDG_CACHE_HOME=$ROOT/cache PYTHONWARNINGS=ignore CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-0}
cat "$OUT/cpu_allocation.txt"
echo "################ usable cores U = $NCPU (limited by: $CPUSRC; --vcpus $VCPUS). All thread and process counts of the timed parts are U."
export PY=$ROOT/conda_env/bin/python MAMBA_ROOT_PREFIX=$ROOT/mm PIP_NO_CACHE_DIR=1

must S0_check 'sha256sum -c --quiet SHA256SUMS; echo "checksums ok"
  nvidia-smi -q -i 0 | grep -v -i -E "serial|uuid|bus id|board id" > $OUT/nvidia-smi-q.txt; nvidia-smi
  lscpu > $OUT/lscpu.txt; grep -E "Model name|^CPU\(s\)|Thread\(s\) per core|Core\(s\)|Socket|Hypervisor" $OUT/lscpu.txt
  free -g | tee $OUT/memory.txt; df -h . | tee $OUT/disk.txt; $NVCC --version | tee $OUT/nvcc.txt; g++ --version | head -1'

must S1a_env 'mkdir -p bin_mm; curl -fLs https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C bin_mm --strip-components=1 bin/micromamba
  bin_mm/micromamba --version
  bin_mm/micromamba create -y -p $ROOT/conda_env --file env/conda-explicit.txt
  bin_mm/micromamba create -y -p $ROOT/conda_tools -c conda-forge git cmake make
  PATH=$ROOT/conda_tools/bin:$PATH $PY -m pip install -q --no-deps -r env/requirements.pip.txt'

must S1b_build 'CM=$ROOT/conda_tools/bin/cmake
  $CM -S . -B build-cuda -DWITH_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=$ARCH -DCMAKE_CUDA_COMPILER=$NVCC > $OUT/cmake_cuda.log
  $CM --build build-cuda -j $NCPU >> $OUT/cmake_cuda.log
  CXX=$(ls $ROOT/conda_env/bin/*-conda-linux-gnu-g++ | head -1)
  $CM -S . -B build-packer -DWITH_NATIVE_PACKER=ON -DCMAKE_CXX_COMPILER=$CXX -DCMAKE_PREFIX_PATH=$ROOT/conda_env > $OUT/cmake_packer.log
  $CM --build build-packer -j $NCPU --target pack_native >> $OUT/cmake_packer.log
  echo "cmake builds ok (cpu_engine, arm_a, pack_native)"
  PYTHONPATH=python $PY -c "from cuda_smarts import gpu, cpu, pack_native; import rdkit; assert rdkit.__version__ == \"2026.03.6\", rdkit.__version__; gpu.lib(); cpu.lib(); pack_native.load(); print(\"JIT builds ok, RDKit\", rdkit.__version__)"'

step S2a_patterns 'timeout 600 $PY experiments/exp-010/fetch_patterns.py' || echo "pattern sets not built: the tests that need them are skipped"
must S2b_tests 'rc=0; for p in python native; do echo "-- default packer $p"; CUDA_SMARTS_PACKER=$p $PY -m pytest tests -m "not baseline" -p no:cacheprovider -rs 2>&1 | tee $OUT/pytest_$p.log || rc=1; done; exit $rc'
must S2c_guard '$PY experiments/exp-008/cloud/guard_list.py $ARCH $OUT/guard.json'

must S3_gate 'for s in 100k full; do $PY experiments/exp-008/cloud/match_stage.py gate $s --threads $NCPU --procs $FBPROCS --out $OUT/S3_gate; done'
step S3b_calibration '$PY experiments/exp-008/cloud/calibrate.py $NCPU $OUT/calibration.json'; rcal=$?
if [ $rcal = 0 ]; then CALIB=passed; S4OPT=; else CALIB="FAILED (exit $rcal): cpu-d2 in S4 and all of S5 are skipped"; S4OPT=--no-cpu-arm; fi
echo "calibration: $CALIB"; export S4OPT

step S4_matching 'rc=0; for s in 100k full; do bash experiments/exp-008/cloud/withlogs.sh $OUT/S4_matching $PY experiments/exp-008/cloud/match_stage.py timed $s --threads $NCPU --procs $FBPROCS $S4OPT --out $OUT/S4_matching || rc=1; done; exit $rc'; r4=$?
if [ $rcal = 0 ]; then
step S5_end_to_end '$PY -c "import json,os; c=json.load(open(\"experiments/exp-011/step0_config.json\")); n=int(os.environ[\"NCPU\"]); c[\"threads\"]=n; c[\"note\"]=\"exp-008: exp-011 settings, threads = usable CPUs (cpu_allocation.txt)\"; json.dump(c, open(os.environ[\"OUT\"]+\"/s5_config.json\",\"w\"), indent=1)"
  PATH=$ROOT/experiments/exp-008/cloud/bin:$PATH bash experiments/exp-008/cloud/withlogs.sh $OUT/S5_logs $PY experiments/exp-011/harness_session.py --session cloud_e2e --config $OUT/s5_config.json --out $OUT/S5_end_to_end \
    --workloads u1155,w1a --arms G_new,CE_new --procs $NCPU --files "data/exp010/corpus/chembl_*.smi" --ref refs/ref_s5.json'; r5=$?
else
  r5=skipped; printf 'S5_end_to_end\tskipped (calibration)\t0\n' >> "$STATUS"; echo "== S5 skipped: calibration failed"
fi
if [ $r4 = 0 ] && [ $r5 = 0 ]; then FINAL=complete
elif [ $r4 = 0 ] && [ $rcal != 0 ]; then FINAL="exactness and GPU matching complete; cpu-d2 and S5 skipped (calibration failed)"
else FINAL="incomplete (S4 rc=$r4, S5 rc=$r5)"; fi
cat "$STATUS"
[ "$FINAL" = complete ]
