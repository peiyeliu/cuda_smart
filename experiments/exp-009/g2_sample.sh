#!/usr/bin/env bash
# G2: SIGMo's own sample run on its shipped data (scripts/run_sigmo.sh "core" commands), unmodified binary.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
set +u; . "$here/env.sh"; set -u
S=$EXP009_HOME/src/SIGMo
out=${JOB_OUT:?}
sha256sum "$S/build/sigmo" "$S"/data/SIGMO/{query,data}.dat | tee "$out/inputs.sha256"
git -C "$S" log -1 --format=%H; git -C "$S" status --porcelain
for i in 0 1 2 3 4 5 6; do
  for mode in first all; do
    flag=(); [ $mode = all ] && flag=(--find-all)
    echo "== iterations=$i find-$mode"
    /usr/bin/time -f "wall_s=%e maxrss_kb=%M" "$S/build/sigmo" -i $i -Q "$S/data/SIGMO/query.dat" -D "$S/data/SIGMO/data.dat" -c query "${flag[@]}" \
      > "$out/sigmo_${mode}_i${i}.log" 2> "$out/sigmo_${mode}_i${i}.err" || { echo "FAILED rc=$?"; tail -5 "$out/sigmo_${mode}_i${i}.log" "$out/sigmo_${mode}_i${i}.err"; exit 1; }
    grep -E "Matches|Total time|Join time|Total allocated" "$out/sigmo_${mode}_i${i}.log" | tail -5; tail -1 "$out/sigmo_${mode}_i${i}.err"
  done
done
