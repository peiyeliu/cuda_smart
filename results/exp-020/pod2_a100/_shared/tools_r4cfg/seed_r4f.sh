#!/bin/bash
# usage: seed_r4f.sh SRC DST ARM  : seeds DST results.jsonl with the repeat rows of ONE arm (no decision row) of SRC folder, writes SEEDED.txt
source /workspace/pods/pod2/tools/env4.sh
S=$CS_OUT_DIR/$1; D=$CS_OUT_DIR/$2; mkdir -p $D
[ -s $D/results.jsonl ] && { echo dst not empty; exit 1; }
python3 - "$S/results.jsonl" "$D/results.jsonl" "$D/SEEDED.txt" "$1" "$3" <<'PY'
import sys, json, hashlib
src, dst, txt, name, arm = sys.argv[1:6]
sha = hashlib.sha256(open(src,'rb').read()).hexdigest()
n = 0; lines = []
with open(dst, 'w') as o:
    for l in open(src):
        r = json.loads(l)
        if r.get('kind') == 'repeat' and r.get('arm') == arm:
            o.write(l); n += 1
            lines.append('%s\t%s\t%s\t%s' % (r.get('kind'), r.get('cell'), r.get('arm'), r.get('rep')))
open(txt, 'w').write('rows of arm %s copied from %s/results.jsonl (sha256 of the source file at copy time: %s); no decision row, no other arm\nkind\tcell\tarm\trep\n' % (arm, name, sha) + '\n'.join(lines) + '\n%d rows\n' % n)
print(n, 'rows', sha[:16])
PY
sha256sum $D/results.jsonl > $D/SEEDED.sha256
