#!/usr/bin/env bash
# G3 debugging: every single-query run of g3_run.py crashed. Find which input property triggers it (unmodified binary).
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd); repo=$(cd "$here/../.." && pwd)
set +u; . "$here/env.sh"; set -u
S=$EXP009_HOME/src/SIGMo; out=${JOB_OUT:?}; Q=$S/data/SIGMO/query.dat; D=$S/data/SIGMO/data.dat
cd "$out"
# queries 354 (4 atoms) and 102; as a single graph, replicated, and the first N graphs of SIGMo's own query file
sed -n '355p' "$Q" > one.dat; sed -n '103p' "$Q" > one_b.dat
for n in 2 4 16 64; do for i in $(seq $n); do cat one.dat; done > rep$n.dat; done
for n in 1 2 8 32 128; do head -n $n "$Q" > head$n.dat; done
head -n 2000 "$D" > d2000.dat
run() { local name=$1; shift; timeout 120 "$S/build/sigmo" -c query "$@" > "$name.log" 2> "$name.err"; local rc=$?
  echo "$name rc=$rc matches=$(grep -o '# Matches: [0-9.]*' "$name.log" | awk '{print $3}') last='$(grep -v '^$' "$name.log" | tail -1 | cut -c1-70)'"; }
for q in one one_b rep2 rep4 rep16 rep64 head1 head2 head8 head32 head128; do run "$q" -i 5 -Q $q.dat -D "$D" --skip-candidates-analysis; done
run one_d2000 -i 5 -Q one.dat -D d2000.dat --skip-candidates-analysis
run one_analysis -i 5 -Q one.dat -D "$D"
run one_findall -i 5 -Q one.dat -D "$D" --find-all --skip-candidates-analysis
run one_i0 -i 0 -Q one.dat -D "$D" --skip-candidates-analysis
run one_skipjoin -i 5 -Q one.dat -D "$D" --skip-join --skip-candidates-analysis
run one_mulq -i 5 -Q one.dat -D "$D" -q 64 --skip-candidates-analysis
