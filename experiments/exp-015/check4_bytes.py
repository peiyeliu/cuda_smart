#!/usr/bin/env python
"""exp-015 check 4: packed bytes (every .cspk section, routing lists, blobs) of the Python and the native packer, cleaned tree vs the pre-cleanup
tree, on the 1,000 test molecules and edge100k. usage (repo root / job snapshot): check4_bytes.py <pre-cleanup git rev> <out dir>"""
import hashlib, json, os, subprocess, sys
CORPORA = dict(sample1000="tests/data/chembl36_sample1000.smi", edge100k="data/exp010/corpus/edge.smi")


def dump(tree, out):
    sys.path.insert(0, os.path.join(tree, "python"))
    import numpy as np
    import cuda_smarts as cs
    from cuda_smarts.pack import SECTIONS
    assert os.path.abspath(cs.__file__).startswith(os.path.abspath(tree) + os.sep), cs.__file__
    h = lambda a: hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
    res = {}
    for name, f in CORPORA.items():
        smiles = [l.split()[0] for l in open(f) if l.strip() and not l.startswith("#")]
        for packer in ("python", "native"):
            with cs.Matcher([], "cpu", procs=22, packer=packer, invalid="false") as m:
                assert m.info()["packer"] == packer, m.info()
                c = m.pack(smiles)
            d = {"part%03d_W%d_%s" % (i, p["W"], s): h(p[s]) for i, p in enumerate(c.parts) for s in SECTIONS}
            d.update(n=len(smiles), n_parts=len(c.parts), n_fallback=len(c.fallback), n_invalid=len(c.invalid), fallback=h(c.fallback), invalid=h(c.invalid), blob_off=h(c.blob_off), blobs=h(c.blobs))
            res["%s|%s" % (name, packer)] = d
    json.dump(res, open(out, "w"), indent=1)


def main():
    if sys.argv[1] == "--dump":
        return dump(sys.argv[2], sys.argv[3])
    rev, out = sys.argv[1], sys.argv[2]; pre = os.path.join(out, "pre_tree"); os.makedirs(pre, exist_ok=True)
    subprocess.run("git archive %s python csrc | tar -x -C %s" % (rev, pre), shell=True, check=True)
    got = {}
    for label, tree in (("pre", pre), ("cleaned", ".")):
        p = os.path.join(out, "bytes_%s.json" % label)
        subprocess.run([sys.executable, __file__, "--dump", tree, p], check=True); got[label] = json.load(open(p))
    bad = []
    for name in CORPORA:
        ref = got["pre"]["%s|python" % name]
        for label in got:
            for packer in ("python", "native"):
                d = got[label]["%s|%s" % (name, packer)]; same = d == ref
                print("%-10s %-7s %-6s n=%d parts=%d sections equal to pre-cleanup Python packer: %s" % (name, label, packer, d["n"], d["n_parts"], same))
                if not same: bad.append((name, label, packer, sorted(k for k in set(d) | set(ref) if d.get(k) != ref.get(k))[:8]))
    print("CHECK 4", "FAILED %s" % bad if bad else "PASSED"); sys.exit(1 if bad else 0)


if __name__ == "__main__": main()
