#!/bin/bash
# One command: compute-sanitizer memcheck over GPU modes 0-13, dense (cs_match) and COO (cs_match_coo), small valid sample, plus the kept T3 versions of modes 0 and 10,
# the 128-atom limit, 16 warps with budget 1,000 and mode 13 on molecules above 256 atoms (experiments/exp-018/memcheck_modes.py). The long-launch test
# (python -m pytest tests/gpu/test_many_launches.py, modes 0-13 and the T3 versions, shuffled) is separate: run it on Pod 1 only.
# usage: bash experiments/exp-018/run_memcheck.sh [OUT_DIR]   (from the repository root, library built, cuda_smarts importable or python/ present)
# Exit code is non-zero on any sanitizer finding, any Python error, or when the sanitizer cannot instrument the device
# (it cannot on WSL2: "Failed to initialize WDDM debugger interface"). The full log is OUT_DIR/memcheck.log.
set -u
OUT=${1:-memcheck_out}; mkdir -p "$OUT"
export PYTHONPATH="${PYTHONPATH:-}:$PWD/python"
SAN=${COMPUTE_SANITIZER:-compute-sanitizer}
if [ "${NO_SANITIZER:-0}" = 1 ]; then   # the laptop (WSL2) cannot run the sanitizer: the same launches without it (checks that the script and the launches work)
  python experiments/exp-018/memcheck_modes.py 20 40 2>&1 | tee "$OUT/memcheck.log"; rc=${PIPESTATUS[0]}
else
  "$SAN" --tool memcheck --error-exitcode 9 --log-file "$OUT/memcheck.log" python experiments/exp-018/memcheck_modes.py 20 40
  rc=$?
fi
echo "memcheck exit code $rc (0 = no finding; see $OUT/memcheck.log)"
tail -3 "$OUT/memcheck.log"
exit $rc
