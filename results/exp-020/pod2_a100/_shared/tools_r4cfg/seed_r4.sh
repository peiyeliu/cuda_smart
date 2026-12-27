#!/bin/bash
# usage: seed_r4.sh SRC_FOLDER_NAME(or ph1) DST_NAME  : seeds DST results.jsonl with the repeat+decision rows of SRC (not the projection row) and writes SEEDED.txt
source /workspace/pods/pod2/tools/env4.sh
S=$CS_OUT_DIR/$1; D=$CS_OUT_DIR/$2; mkdir -p $D
[ -s $D/results.jsonl ] && { echo dst not empty; exit 1; }
python3 - "$S/results.jsonl" "$D/results.jsonl" "$D/SEEDED.txt" "$1" <<'PY'
import sys, json, hashlib
src, dst, txt, name = sys.argv[1:5]
sha = hashlib.sha256(open(src,'rb').read()).hexdigest()
n = 0; lines = []
with open(dst, 'w') as o:
    for l in open(src):
        r = json.loads(l)
        if r.get('kind') in ('repeat', 'decision'):
            o.write(l); n += 1
            lines.append('%s\t%s\t%s\t%s' % (r.get('kind'), r.get('cell'), r.get('arm'), r.get('rep')))
open(txt, 'w').write('rows copied into this folder from %s/results.jsonl (sha256 of the source file at copy time: %s); the projection row is not copied\nkind\tcell\tarm\trep\n' % (name, sha) + '\n'.join(lines) + '\n%d rows\n' % n)
print(n, 'rows', sha[:16])
PY
sha256sum $D/results.jsonl > $D/SEEDED.sha256
