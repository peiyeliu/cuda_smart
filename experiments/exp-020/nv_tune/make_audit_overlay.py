"""stages.json copy in which the named cells carry "audit": true (run_stage.py: an nvMolKit arm's disagreements with RDKit are then recorded in the row field `disagreement` instead of stopping the stage;
our own arms and RDKit still stop it). The bundle is not changed; the copy, overlay_stages.diff and info are saved with the outputs.
usage: make_audit_overlay.py --configs BUNDLE/experiments/runpod_suite/configs --out DIR --cells chembl100k,chemblfull,..."""
import argparse, difflib, hashlib, json, os, re, sys


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--configs", required=True); ap.add_argument("--out", required=True); ap.add_argument("--cells", required=True); a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True); st = open(os.path.join(a.configs, "stages.json")).read(); s2 = st
    for c in a.cells.split(","):
        pat = re.compile(r'(\n(\s*)"id": "%s",\n)' % re.escape(c)); m = pat.findall(s2)
        if len(m) != 1: sys.exit("cell %s: %d matches in stages.json" % (c, len(m)))
        s2 = pat.sub(lambda mm: mm.group(1) + mm.group(2) + '"audit": true,\n', s2, count=1)
    o, n = json.loads(st), json.loads(s2)
    def cells(x): return {c["id"]: c for stg in x["stages"].values() for c in stg["cells"]} if isinstance(x.get("stages"), dict) else None
    found = [0]
    def walk(a1, b1):
        if isinstance(a1, dict) and isinstance(b1, dict):
            if "id" in b1 and b1["id"] in a.cells.split(",") and b1.get("audit") is True and "audit" not in a1:
                found[0] += 1; b1 = {k: v for k, v in b1.items() if k != "audit"}
            assert set(a1) == set(b1), (set(a1) ^ set(b1)); [walk(a1[k], b1[k]) for k in a1]
        elif isinstance(a1, list):
            assert len(a1) == len(b1); [walk(x, y) for x, y in zip(a1, b1)]
        else: assert a1 == b1
    walk(o, n); assert found[0] == len(a.cells.split(",")), found
    open(os.path.join(a.out, "stages_audit.json"), "w").write(s2)
    diff = "".join(difflib.unified_diff(st.splitlines(True), s2.splitlines(True), "bundle/stages.json", "overlay/stages_audit.json")); open(os.path.join(a.out, "overlay_stages.diff"), "w").write(diff)
    info = dict(cells=a.cells.split(","), bundle_stages_sha256=hashlib.sha256(st.encode()).hexdigest(), overlay_sha256=hashlib.sha256(s2.encode()).hexdigest()); json.dump(info, open(os.path.join(a.out, "overlay_stages_info.json"), "w"), indent=1); print(json.dumps(info, indent=1))


if __name__ == "__main__":
    main()
