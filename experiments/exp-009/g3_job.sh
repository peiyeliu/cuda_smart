#!/usr/bin/env bash
# G3 correctness sanity (GPU job). Needs only numpy besides SIGMo's converter dependencies (exp-009 private env).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); repo=$(cd "$here/../.." && pwd)
set +u; . "$here/env.sh"; set -u
S=$EXP009_HOME/src/SIGMo
sha256sum "$S/build/sigmo" "$S/data/SIGMO/data.dat" "$repo/data/er/gt/R3_er.npz" "$repo/data/er/query.smarts"
"$EXP009_HOME/env/bin/python" "$here/g3_run.py" "$repo" "${JOB_OUT:?}"
