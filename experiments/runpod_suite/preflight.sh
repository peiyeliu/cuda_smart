#!/bin/bash
# Pod preflight: cores and quota, CPU model, GPU, driver, CUDA, RDKit headers against the installed RDKit, nvMolKit environments, disk, memory,
# presence of the token (never printed). Exit status non-zero when a required item fails. Options by environment variable:
#   MIN_VCPUS (16)  MIN_DISK_GB (200)  MIN_MEM_GB (32)  NVMOLKIT_PYTHONS ("0.7.0=<python> 0.8.0=<python>"; empty = not checked)  PYTHON (python)
PY=${PYTHON:-python}; fail=0
ok() { echo "[ ok ] $*"; }; bad() { echo "[FAIL] $*"; fail=1; }; warn() { echo "[warn] $*"; }
quota=$($PY - <<'P'
import sys, os
sys.path.insert(0, os.environ.get("CS_PYTHONPATH", "python"))
try:
    from cuda_smarts.fallback import core_budget; print(core_budget())
except Exception:
    print(len(os.sched_getaffinity(0)))
P
)
[ "${quota:-0}" -ge "${MIN_VCPUS:-16}" ] && ok "core budget $quota (affinity and cgroup quota)" || bad "core budget ${quota:-?} < ${MIN_VCPUS:-16}"
echo "cpu: $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2 | sed 's/^ //') ($(nproc) visible)"; lscpu | grep -E "Thread|Core|Socket" | sed 's/^/     /'
if nvidia-smi -L >/dev/null 2>&1; then
  ok "gpu: $(nvidia-smi --query-gpu=name,driver_version,memory.total,compute_cap --format=csv,noheader | tr '\n' ';')"
  nvcc --version 2>/dev/null | tail -1 | sed 's/^/     nvcc: /' || warn "nvcc not found"
  # the memory check (experiments/exp-018/run_memcheck.sh) needs compute-sanitizer on the pod; REQUIRE_SANITIZER=0 turns the failure into a warning (the laptop, WSL2, cannot run it)
  san=${COMPUTE_SANITIZER:-compute-sanitizer}
  if command -v "$san" >/dev/null 2>&1; then ok "compute-sanitizer: $("$san" --version 2>/dev/null | tail -1)"
  elif [ "${REQUIRE_SANITIZER:-1}" = 1 ]; then bad "compute-sanitizer not found (install the CUDA toolkit sanitizer, or set COMPUTE_SANITIZER)"
  else warn "compute-sanitizer not found"; fi
else bad "no GPU visible (nvidia-smi)"; fi
$PY - <<'P' || fail=1
import sys, os
try:
    import rdkit; from rdkit import rdBase
    print("[ ok ] rdkit", rdBase.rdkitVersion)
    pre = os.environ.get("CONDA_PREFIX", sys.prefix); hdr = os.path.join(pre, "include", "rdkit", "GraphMol", "GraphMol.h")
    if not os.path.exists(hdr): print("[FAIL] RDKit headers not found at", hdr); sys.exit(1)
    v = [l for l in open(os.path.join(pre, "include", "rdkit", "RDGeneral", "versions.h")) if "RDKIT_VERSION" in l and "define" in l] if os.path.exists(os.path.join(pre, "include", "rdkit", "RDGeneral", "versions.h")) else []
    print("[ ok ] rdkit headers present;", (v[0].strip() if v else "version macro not read"))
except Exception as e:
    print("[FAIL] rdkit:", e); sys.exit(1)
P
for kv in ${NVMOLKIT_PYTHONS:-}; do
  v=${kv%%=*}; p=${kv#*=}
  got=$($p -c "import nvmolkit, sys; print(getattr(nvmolkit,'__version__','?'))" 2>&1 | tail -1)
  [ "$got" = "$v" ] && ok "nvMolKit $v in $p" || bad "nvMolKit $v expected, got '$got' ($p)"
done
free=$(df -Pk "${CS_OUT_DIR:-.}" 2>/dev/null | awk 'NR==2{print int($4/1048576)}'); [ "${free:-0}" -ge "${MIN_DISK_GB:-200}" ] && ok "free disk ${free} GB" || bad "free disk ${free:-?} GB < ${MIN_DISK_GB:-200}"
mem=$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo)
cg=$(cat "${CS_CGROUP_ROOT:-/sys/fs/cgroup}/memory.max" 2>/dev/null || cat "${CS_CGROUP_ROOT:-/sys/fs/cgroup}/memory/memory.limit_in_bytes" 2>/dev/null); case "$cg" in ''|*[!0-9]*) ;; *) [ ${#cg} -ge 19 ] && cg=max;; esac   # v2 memory.max, or v1 memory.limit_in_bytes (>= 2**60 = no limit)
if [ -n "$cg" ] && [ "$cg" != max ]; then cgg=$((cg / 1073741824)); ok "container memory limit (cgroup memory.max) ${cgg} GiB; the host's MemAvailable (${mem} GB) says nothing about it"; [ "$cgg" -lt "${mem:-0}" ] && mem=$cgg; fi
[ "${mem:-0}" -ge "${MIN_MEM_GB:-32}" ] && ok "memory available to the run ${mem} GB" || bad "memory available to the run ${mem:-?} GB < ${MIN_MEM_GB:-32}"
if [ -n "${CS_EXP010_PYTHON:-}" ] || [ -n "${NEED_EXP010:-}" ]; then   # R4 (cold runs through the exp-010 harness): its environment and pattern files
  e=${CS_EXP010_PYTHON:-}; [ -n "$e" ] && [ -x "$e" ] && ok "exp-010 Python $e" || bad "CS_EXP010_PYTHON is not set or not executable (the pinned exp-010 environment, experiments/exp-010/requirements.txt)"
  [ -n "$e" ] && [ -x "$e" ] && { $e -c "import medchem, rd_filters, skfp, rdkit" 2>/dev/null && ok "exp-010 packages import (medchem, rd_filters, skfp)" || bad "exp-010 packages do not import in $e"; \
    (cd "${CS_REPO:-.}" && "$e" experiments/exp-010/fetch_patterns.py --check >/dev/null 2>&1) && ok "data/exp010/patterns equals experiments/exp-010/patterns.sha256.json" || bad "data/exp010/patterns missing or different (prepare_data.py --what exp010)"; }
  R10=${CS_REPO:-.}; [ -f "$R10/data/exp010/talus/kr_filtered_atomtypes.py" ] && ok "talus present" || bad "data/exp010/talus missing (prepare_data.py --what exp010)"
fi
[ -n "${HF_TOKEN:-}" ] && ok "HF_TOKEN present (not printed)" || warn "HF_TOKEN not set (only local transfer works)"
exit $fail
