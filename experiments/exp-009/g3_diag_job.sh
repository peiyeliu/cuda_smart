#!/usr/bin/env bash
# G3 diagnostic after the fail (GPU job, a few minutes).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); repo=$(cd "$here/../.." && pwd)
set +u; . "$here/env.sh"; set -u
S=$EXP009_HOME/src/SIGMo
sha256sum "$S/build/sigmo" "$S/data/SIGMO/data.dat" "$repo/data/er/gt/R3_er.npz" "$repo/data/er/query.smarts"
"$EXP009_HOME/env/bin/python" "$here/g3_diag.py" "$repo" "${JOB_OUT:?}"
