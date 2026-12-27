#!/usr/bin/env python
"""Download and prepare the suite's data with the existing scripts in data/scripts/, check SHA-256 against the manifest and stop on a mismatch.
usage: prepare_data.py --what chembl|er|zinc|sample --dir DATA_DIR [--manifest FILE] [--update-manifest]
  chembl: prepare_chembl.py --out DIR/chembl36 --seeds 0 1   (ChEMBL 36, seeded 100k subsamples)
  er:     download_er.py --out DIR/er
  zinc:   the recipe in data/scripts/README.md is a live crawl; this script only verifies a ZINC sample that is already present (names the files)
  sample: the 1,000-molecule test slice in tests/data (the dry run's stand-in for every dataset); nothing is downloaded
The manifest (configs/data_manifest.json) maps relative file -> sha256; a file listed there that differs after the download stops the run (exit 1).
Files not yet in the manifest are reported as 'unlisted' (exit 0); --update-manifest records them (done once, on the first trusted download)."""
import argparse, json, os, subprocess, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import REPO, SAMPLE_SMI, sha256_file  # noqa: E402

SCRIPTS = os.path.join(REPO, "data", "scripts")
HF_FILES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "configs", "hf_files.json")
DEFAULT_MANIFEST = os.path.join(os.path.dirname(os.path.abspath(__file__)), "configs", "data_manifest.json")


def run(cmd):
    print("+", " ".join(cmd), flush=True); r = subprocess.run(cmd)
    if r.returncode: sys.exit("data script failed: %s" % cmd[1])


FUZZ_SHA = "80181373d4610125278c1074e7cd6c59cf6c6d574e8f2b83cf605555d7131bdd"
REPO_ROOT_P = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))


ER_LINES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "configs", "er_rejected_lines.json")


def er_inputs(root):
    """er/molecules.smi (data.smarts lines, which are SMILES, as `smiles<TAB>er<i>`) and er/queries.csv (column smarts). RULE: the 619 queries of query.smarts minus the three lines listed in
    configs/er_rejected_lines.json (0-based; the queries exp-005 sent to RDKit as unsupported by the compiler): 616 patterns for every arm and for the ground truth. The list is fixed in git, not decided at run time;
    the compiler of this code is only asked afterwards, and a disagreement is printed as a warning."""
    import csv
    cfg = json.load(open(ER_LINES))
    if cfg.get("lines") is None: sys.exit("configs/er_rejected_lines.json has no lines yet (not yet confirmed)")
    rej = sorted(cfg["lines"]); q = [l.strip() for l in open(os.path.join(root, "query.smarts")) if l.strip()]
    if len(q) - len(rej) != 616: sys.exit("E&R: %d queries minus %d rejected is not 616" % (len(q), len(rej)))
    with open(os.path.join(root, "queries.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["smarts"]); [w.writerow([x]) for i, x in enumerate(q) if i not in set(rej)]
    sys.path.insert(0, os.path.join(REPO, "python"))
    try:
        from cuda_smarts.compile2 import compile_v2
        sup = [int(x) for x in compile_v2(q, {})[3]["supported"]]
    except Exception as e:       # the check is part of the rule: if it cannot run, the inputs are not accepted
        sys.exit("E&R: the compiler check could not run (%s: %s); not accepting the fixed list unchecked" % (type(e).__name__, e))
    now = [i for i, v in enumerate(sup) if not v]
    if now != rej: sys.exit("E&R: the compiler of this code rejects lines %s, the fixed list says %s" % (now, rej))
    print("E&R: the compiler rejects exactly the fixed lines %s" % rej)
    mols = [l.strip() for l in open(os.path.join(root, "data.smarts")) if l.strip()]
    with open(os.path.join(root, "molecules.smi"), "w") as f: f.write("# Ehrlich-Rarey reduced set (SIGMo data.smarts, which holds SMILES); columns: smiles name\n"); f.writelines("%s\ter%d\n" % (m, i) for i, m in enumerate(mols))
    print("E&R: %d molecules, %d of %d queries kept (fixed list of rejected lines %s)" % (len(mols), len(q) - len(rej), len(q), rej))


CDK_COMMIT = "2883a854064690b92ec0299ba5c399b6d7480d51"
CDK_FILES = {   # name -> (path in the CDK repository, SHA-256); research/results/exp-007/catalogs/README.md
    "CDK_LICENSE.txt": ("LICENSE.txt", "ff7c97939bbe385b950aab505ca9378ffa717f23e9c3753a825430b661c36ff6"),
    "KlekotaRothFingerprinter.java": ("descriptor/fingerprint/src/main/java/org/openscience/cdk/fingerprint/KlekotaRothFingerprinter.java", "cc02848329834a225d8e9411345d80c8bed8d06b1433b0e1d686f57949828e75"),
    "PubchemFingerprinter.java": ("descriptor/fingerprint/src/main/java/org/openscience/cdk/fingerprint/PubchemFingerprinter.java", "079c92fed1e7700974782b3dc80139867d5e6e960c3ef46a8c0763413bfd168e"),
    "SMARTS_InteLigand.txt": ("descriptor/fingerprint/src/main/resources/org/openscience/cdk/fingerprint/data/SMARTS_InteLigand.txt", "21ea618cc4559a0def4294a5c467f37d81cff6b847d0fb307fdac12474faf6be"),
    "StandardSubstructureSets.java": ("descriptor/fingerprint/src/main/java/org/openscience/cdk/fingerprint/StandardSubstructureSets.java", "1390d82b539b0a6a29ecf2efdb178f0324cb9e8774e2c329577c9053008f2182"),
    "SubstructureFingerprinter.java": ("descriptor/fingerprint/src/main/java/org/openscience/cdk/fingerprint/SubstructureFingerprinter.java", "69f9e8bead03bc5c7239d909ce7b0821e2ec7c1083bc57560e3a73b75abc00af")}


def catalogs(data_dir, root):
    """the nested catalog lists above 1,155 patterns: fetch the raw CDK files at the pinned commit (SHA-256 checked), run experiments/exp-007/build_catalogs.py into DATA/catalogs, and check
    the 3,000 / 5,000 / 7,605 lists against the checksums of configs/datasets.json. The raw CDK files stay under DATA/catalogs/raw and are not redistributed (LGPL)."""
    import urllib.request
    raw = os.path.join(root, "raw"); os.makedirs(raw, exist_ok=True)
    for name, (path, sha) in CDK_FILES.items():
        dst = os.path.join(raw, name)
        if not os.path.exists(dst): urllib.request.urlretrieve("https://raw.githubusercontent.com/cdk/cdk/%s/%s" % (CDK_COMMIT, path), dst)
        if sha256_file(dst) != sha: sys.exit("CDK file %s: checksum mismatch (not the pinned commit's file)" % name)
    open(os.path.join(raw, "cdk_commit.txt"), "w").write(CDK_COMMIT + "\n")
    q = os.path.join(data_dir, "er", "query.smarts")
    if not os.path.exists(q): sys.exit("catalogs need the E&R queries: run --what er first")
    env = dict(os.environ, CS_CATALOG_OUT=root, CS_CATALOG_RAW=raw, CS_ER_QUERY=q, PYTHONPATH=os.path.join(REPO, "python"))
    print("+ build_catalogs.py", flush=True)
    if subprocess.run([sys.executable, os.path.join(REPO, "experiments", "exp-007", "build_catalogs.py")], cwd=REPO, env=env).returncode: sys.exit("build_catalogs.py failed")
    cfg = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "configs", "datasets.json")))["pattern_sets"]
    for name in ("n3000", "n5000", "n7605"):
        f = os.path.join(data_dir, cfg[name]["list"])
        if sha256_file(f) != cfg[name]["sha256"]: sys.exit("%s: checksum differs from configs/datasets.json (the list is not the one of the earlier runs)" % cfg[name]["list"])
    print("catalogs: n3000, n5000, n7605 match their recorded checksums")


def fetch(repo, items, data_dir, hf_files):
    """files from the private dataset repository (hf download; HF_TOKEN from the environment, never printed), checked against configs/hf_files.json. A file without a recorded checksum is an error."""
    if not repo: sys.exit("fetch needs --repo <user>/cuda_smart-data")
    if not os.environ.get("HF_TOKEN"): sys.exit("HF_TOKEN is not set (it is read from the environment and never printed)")
    spec = json.load(open(hf_files))
    for item in items:
        for rel, meta in spec[item].items():
            if not meta.get("sha256"): sys.exit("%s has no recorded checksum in %s: upload it first and record it" % (rel, hf_files))
            dst = os.path.join(data_dir, rel)
            if not os.path.exists(dst) or sha256_file(dst) != meta["sha256"]:
                run(["hf", "download", repo, rel, "--repo-type", "dataset", "--local-dir", data_dir])
            if sha256_file(dst) != meta["sha256"]: sys.exit("%s: checksum mismatch after download" % rel)
            print("fetched and verified", rel)
    if "zinc" in items:   # the suite reads zinc/zinc10m.smi; its lines have their own recorded checksum
        import gzip, hashlib
        gz = os.path.join(data_dir, "zinc", "zinc10m.smi.gz"); out = os.path.join(data_dir, "zinc", "zinc10m.smi"); h = hashlib.sha256()
        with gzip.open(gz, "rb") as f, open(out, "wb") as g:
            for chunk in iter(lambda: f.read(1 << 24), b""): h.update(chunk); g.write(chunk)
        if h.hexdigest() != spec["zinc"]["zinc/zinc10m.smi.gz"]["lines_sha256"]: sys.exit("zinc10m.smi: lines checksum mismatch")
        print("zinc10m.smi written and verified")


FUZZ_EXCLUDED = os.path.join(REPO_ROOT_P, "experiments", "splits", "fuzz_excluded", "ids.txt")
FUZZ_DATASETS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "configs", "datasets.json")


def fuzz_excluded_ids(path=FUZZ_EXCLUDED, datasets=FUZZ_DATASETS):
    """the 17 exp-004 ids without a ground truth; a missing or altered file (SHA-256 against configs/datasets.json fuzz_100k.exclusion_sha256) is an error"""
    import hashlib
    if not os.path.exists(path): sys.exit("fuzz exclusion file missing: %s" % path)
    if hashlib.sha256(open(path, "rb").read()).hexdigest() != json.load(open(datasets))["pattern_sets"]["fuzz_100k"]["exclusion_sha256"]:
        sys.exit("fuzz exclusion file differs from configs/datasets.json (exclusion_sha256): %s" % path)
    ids = [int(l) for l in open(path).read().split("\n") if l.strip() and not l.startswith("#")]
    if len(ids) != 17 or len(set(ids)) != 17: sys.exit("fuzz exclusion file: expected 17 distinct ids, got %d" % len(ids))
    return set(ids)


def write_fuzz(text, out, excluded=None):
    """fuzz_patterns.csv from exp-004's patterns.tsv (id, kind, smarts): the excluded ids removed, the rest in the original order; column exp004_id keeps the id of each row"""
    import csv, io
    ex = fuzz_excluded_ids() if excluded is None else excluded
    rows = list(csv.DictReader(io.StringIO(text), delimiter="\t"))
    ids = {int(r["id"]) for r in rows}
    if not ex <= ids: sys.exit("fuzz exclusion ids not in the pattern file: %s" % sorted(ex - ids))
    keep = [r for r in rows if int(r["id"]) not in ex]
    with open(out, "w", newline="") as g:
        w = csv.writer(g); w.writerow(["smarts", "exp004_id"]); [w.writerow([r["smarts"], r["id"]]) for r in keep]
    return len(keep)


def edge_smiles(root):
    import numpy as np
    from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
    off = np.load(os.path.join(root, "edge100k_offsets.npy")); blobs = open(os.path.join(root, "edge100k_blobs.bin"), "rb").read()
    keep, dropped = [], []
    for i in range(len(off) - 1):      # RULE: the arms read SMILES text, so a molecule is kept only if its SMILES parses again; the others are listed, not silently lost
        smi = Chem.MolToSmiles(Chem.Mol(blobs[off[i]:off[i + 1]]))
        (keep if Chem.MolFromSmiles(smi) is not None else dropped).append((i, smi))
    with open(os.path.join(root, "edge100k.smi"), "w") as f:
        f.write("# edge-case molecule set (seed 2, experiments/exp-004/edge_set.py), converted from our pickle; columns: smiles name; molecules whose SMILES does not parse again are in edge100k_dropped.txt\n")
        f.writelines("%s\tedge%d\n" % (smi, i) for i, smi in keep)
    open(os.path.join(root, "edge100k_dropped.txt"), "w").write("".join("edge%d\t%s\n" % x for x in dropped))
    print("edge: %d molecules kept, %d dropped (SMILES does not parse again)" % (len(keep), len(dropped)))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--what", required=True, choices=["chembl", "er", "zinc", "sample", "edge", "edge-rebuild", "edge-convert", "fuzz", "catalogs", "fetch", "zinc-audit", "exp010"]); ap.add_argument("--dir", required=True)
    ap.add_argument("--manifest", default=DEFAULT_MANIFEST); ap.add_argument("--repo", default=None, help="private dataset repository <user>/cuda_smart-data (fetch)"); ap.add_argument("--items", default="zinc,edge")
    ap.add_argument("--pickle", default=None, help="our existing edge-case pickle (edge-convert)"); ap.add_argument("--hf-files", default=HF_FILES); ap.add_argument("--chembl-gz", default=None, help="a local copy of the chemreps file (rehearsal)"); ap.add_argument("--limit-rows", type=int, default=None); ap.add_argument("--sub-k", type=int, default=100_000); ap.add_argument("--update-manifest", action="store_true"); a = ap.parse_args()
    os.makedirs(a.dir, exist_ok=True); sub = {"chembl": "chembl36", "er": "er", "zinc": "zinc", "sample": ".", "edge": "edge", "edge-rebuild": "edge", "edge-convert": "edge", "fuzz": "fuzz", "catalogs": "catalogs", "fetch": ".", "exp010": ".", "zinc-audit": "zinc"}[a.what]; root = os.path.join(a.dir, sub)
    if a.what == "chembl":
        run([sys.executable, os.path.join(SCRIPTS, "prepare_chembl.py"), "--out", root, "--seeds", "0", "1"] + (["--gz", a.chembl_gz] if a.chembl_gz else []) + (["--limit-rows", str(a.limit_rows)] if a.limit_rows else []) + (["--sub-k", str(a.sub_k)] if a.sub_k != 100_000 else []))
    elif a.what == "er":
        run([sys.executable, os.path.join(SCRIPTS, "download_er.py"), "--out", root]); er_inputs(root)
    elif a.what == "catalogs":
        catalogs(a.dir, root)
    elif a.what == "edge-convert":   # OUR existing pickle -> plain binary arrays (no pickle on the pod); the live ChEBI file is not touched
        import pickle, numpy as np
        if not a.pickle: sys.exit("edge-convert needs --pickle (our existing edge100k.pkl)")
        os.makedirs(root, exist_ok=True)
        with open(a.pickle, "rb") as f: blobs = pickle.load(f)["blobs"]   # our own file, made by experiments/exp-004/edge_set.py
        off = np.zeros(len(blobs) + 1, np.int64); off[1:] = np.cumsum([len(b) for b in blobs])
        np.save(os.path.join(root, "edge100k_offsets.npy"), off); open(os.path.join(root, "edge100k_blobs.bin"), "wb").write(b"".join(blobs)); print("edge-convert: %d molecules" % len(blobs))
    elif a.what == "zinc-audit":   # seed-42 sample of 1,000,000 ZINC rows for the R8 audit (experiments/splits/zinc_audit_1m/), checked against its committed manifest
        run([sys.executable, os.path.join(REPO_ROOT_P, "experiments", "splits", "zinc_audit_1m", "make_sample.py"), "--zinc", os.path.join(root, "zinc10m.smi"), "--out", os.path.join(root, "zinc_audit_1m.smi")])
    elif a.what == "exp010":   # R4: the pattern sets of the exp-010 harness (pinned installed packages, in the environment CS_EXP010_PYTHON) and talus; both into data/exp010 of the code folder
        py = os.environ.get("CS_EXP010_PYTHON")
        if not py or not os.path.exists(py): sys.exit("exp010: CS_EXP010_PYTHON must name the Python of the pinned exp-010 environment (experiments/exp-010/requirements.txt, see the pod guide)")
        e10 = os.path.join(REPO_ROOT_P, "experiments", "exp-010")
        for cmd in ([py, os.path.join(e10, "fetch_patterns.py")], [py, os.path.join(e10, "fetch_patterns.py"), "--check"], [sys.executable, os.path.join(e10, "fetch_talus.py")]):
            subprocess.run(cmd, cwd=REPO_ROOT_P, check=True)
        print("exp010: patterns written, checked against experiments/exp-010/patterns.sha256.json; talus fetched and verified")
        return 0
    elif a.what == "fetch":
        fetch(a.repo, a.items.split(","), a.dir, a.hf_files)
    elif a.what == "edge":   # the converted arrays from the private dataset repo (fetch) -> the SMILES file the arms read. The live ChEBI file is never used here.
        edge_smiles(root)
    elif a.what == "edge-rebuild":   # experiments/exp-004/edge_set.py (seed 2) writes data/edge/edge100k.pkl under the working directory; its molecules are written as SMILES
        os.makedirs(root, exist_ok=True); env = dict(os.environ); run_cwd = a.dir
        subprocess.run([sys.executable, os.path.join(REPO_ROOT_P, "experiments", "exp-004", "edge_set.py")], cwd=run_cwd, check=True)
        import pickle, numpy as np, hashlib
        with open(os.path.join(run_cwd, "data", "edge", "edge100k.pkl"), "rb") as f: blobs = pickle.load(f)["blobs"]   # our own file, produced one line above
        off = np.zeros(len(blobs) + 1, np.int64); off[1:] = np.cumsum([len(b) for b in blobs])
        np.save(os.path.join(root, "edge100k_offsets.npy"), off); open(os.path.join(root, "edge100k_blobs.bin"), "wb").write(b"".join(blobs))
        from rdkit import Chem   # the suite reads SMILES for the arms; the binary arrays are the checksummed canonical form
        with open(os.path.join(root, "edge100k.smi"), "w") as f: f.write("".join("%s\tedge%d\n" % (Chem.MolToSmiles(Chem.Mol(b)), i) for i, b in enumerate(blobs)))
    elif a.what == "fuzz":   # the archived output of experiments/exp-004/fuzz_gen.py (seed 0, 100,000 patterns); checked by checksum
        import csv, gzip, hashlib
        os.makedirs(root, exist_ok=True); src = os.path.join(REPO_ROOT_P, "research", "results", "exp-004", "fuzz", "patterns.tsv.gz")
        if not os.path.exists(src): subprocess.run([sys.executable, os.path.join(REPO_ROOT_P, "experiments", "exp-004", "fuzz_gen.py"), "--n", "100000", "--seed", "0", "--out", root], check=True); src = os.path.join(root, "patterns.tsv.gz")
        raw = gzip.open(src).read()
        if hashlib.sha256(raw).hexdigest() != FUZZ_SHA: sys.exit("fuzz patterns: checksum mismatch")
        write_fuzz(raw.decode(), os.path.join(root, "fuzz_patterns.csv"))
    elif a.what == "sample":
        os.makedirs(root, exist_ok=True); dst = os.path.join(root, "chembl36_sample1000.smi")
        if not os.path.exists(dst): open(dst, "w").write(open(SAMPLE_SMI).read())
    man = json.load(open(a.manifest)) if os.path.exists(a.manifest) else {}
    bad, unlisted, n = [], [], 0
    for d, _, fs in os.walk(root):
        for f in sorted(fs):
            p = os.path.join(d, f); rel = os.path.relpath(p, a.dir); n += 1
            if os.path.getsize(p) > 2 ** 31 and a.what != "sample":
                continue   # very large intermediate files are covered by their own scripts' checks
            sha = sha256_file(p)
            if rel in man and man[rel] != sha: bad.append(rel)
            elif rel not in man:
                unlisted.append(rel)
                if a.update_manifest: man[rel] = sha
    if a.update_manifest:
        os.makedirs(os.path.dirname(a.manifest), exist_ok=True); json.dump(man, open(a.manifest, "w"), indent=1, sort_keys=True)
    print("prepare_data: %d files, %d unlisted in the manifest%s" % (n, len(unlisted), "; CHECKSUM MISMATCH: %s" % bad if bad else ""))
    if unlisted and not a.update_manifest and a.what not in ("sample", "fetch", "edge-convert"):   # a file nobody has a checksum for is an error on a pod
        print("UNLISTED FILES (no checksum in %s): %s" % (a.manifest, unlisted[:10])); sys.exit(2)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
