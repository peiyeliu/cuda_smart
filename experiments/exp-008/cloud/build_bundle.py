#!/usr/bin/env python
"""exp-008 v2: build the bundle for the cloud run from one commit plus the listed data files; checksum it; refuse personal data or home paths.
usage (repo root): python experiments/exp-008/cloud/build_bundle.py --commit <sha> --out data/exp008 [--list <SHA256SUMS copy>]"""
import argparse, glob, hashlib, json, os, re, shutil, subprocess, sys, tarfile, tempfile

ap = argparse.ArgumentParser(); ap.add_argument("--commit", required=True); ap.add_argument("--out", default="data/exp008"); ap.add_argument("--list"); a = ap.parse_args()
sha = subprocess.run(["git", "rev-parse", a.commit], capture_output=True, text=True, check=True).stdout.strip()
CODE = ["python", "csrc", "tests", "CMakeLists.txt", "pyproject.toml", "tools/multiarch_check.py",
        "experiments/exp-001/catalogs/union.csv", "experiments/exp-003/catalog/catalog_v2.npz", "experiments/exp-005/catalog_v2_nodedup.npz",
        "experiments/exp-007/t_pipeline.py", "experiments/exp-008/cloud",
        "experiments/exp-010/adapters", "experiments/exp-010/fetch_patterns.py", "experiments/exp-010/patterns.sha256.json", "experiments/exp-010/corpus.sha256.json",
        "experiments/exp-011/harness_arm.py", "experiments/exp-011/harness_session.py", "experiments/exp-011/native_adapters.py", "experiments/exp-011/step0_config.json",
        "experiments/exp-011/conda-explicit.txt", "experiments/exp-011/requirements.pip.txt", "research/results/exp-003/seed1_stats/e7_predicates.csv"]
DATA = ["data/chembl36/packed256", "data/chembl36/packed256_100k", "data/chembl36/blobs.bin", "data/chembl36/blobs.off.npy", "data/chembl36/gt/R3_full.npz",
        "data/chembl36/chunks/chunk_sizes.npy", "data/chembl36/chunks/subsample100k_idx.npy", "data/chembl36/chunks/chunk_000.pkl"] + sorted(glob.glob("data/exp010/corpus/chembl_*.smi"))
M0 = "research/results/exp-011/exp-011-20261128-224653-w50t/gate/ref_matrix_chembl.json"
X0 = "research/results/exp-010/exp-010-20261126-174739-7l3v/gate/ref_chembl.json"
NAME = "cuda_smart_cloud_" + sha[:10]
tmp = tempfile.mkdtemp(prefix="exp008."); S = os.path.join(tmp, NAME); os.makedirs(S)
have = [p for p in CODE if subprocess.run(["git", "cat-file", "-e", "%s:%s" % (sha, p)], capture_output=True).returncode == 0]
missing = sorted(set(CODE) - set(have)); assert not missing, "not in commit %s: %s" % (sha, missing)
ar = subprocess.Popen(["git", "archive", sha, *have], stdout=subprocess.PIPE); subprocess.run(["tar", "-x", "-C", S], stdin=ar.stdout, check=True); assert ar.wait() == 0
shutil.move(os.path.join(S, "experiments/exp-008/cloud/run_validation.sh"), os.path.join(S, "run_validation.sh"))
shutil.copy(os.path.join(S, "experiments/exp-008/cloud/README.md"), os.path.join(S, "README.md"))
os.makedirs(os.path.join(S, "env"))
for f in ("conda-explicit.txt", "requirements.pip.txt"):
    shutil.copy(os.path.join(S, "experiments/exp-011", f), os.path.join(S, "env", f))
edits = []


def edit(path, pattern, repl):
    f = os.path.join(S, path); t = open(f).read(); t2, n = re.subn(pattern, repl, t)
    if n:
        open(f, "w").write(t2); edits.append(dict(file=path, pattern=pattern, replacement=repl, n=n))


edit("experiments/exp-011/harness_session.py", r"/home/[A-Za-z0-9_]+/anaconda3/envs/cs_build/bin/nvcc", "nvcc")
edit("pyproject.toml", r"(?m)^authors = .*\n", "")
edit("pyproject.toml", r"(?ms)^\[project\.urls\]\n.*?\n\n", "")
os.makedirs(os.path.join(S, "refs"))
ref = dict(u1155=json.load(open(M0))["u1155"], w1a=json.load(open(X0))["w1a"]); assert all(len(v) == 12 for v in ref.values())
json.dump(ref, open(os.path.join(S, "refs/ref_s5.json"), "w"))
for p in DATA:
    assert os.path.exists(p), "missing data: " + p
    d = os.path.join(S, p); os.makedirs(os.path.dirname(d), exist_ok=True)
    shutil.copytree(p, d) if os.path.isdir(p) else shutil.copy(p, d)
open(os.path.join(S, "BUNDLE_COMMIT"), "w").write(sha + "\n")
open(os.path.join(S, "NOTICE.txt"), "w").write(
    "ChEMBL 36 data (data/, tests/data/): ChEMBL, EMBL-EBI, licensed CC BY-SA 3.0 (https://creativecommons.org/licenses/by-sa/3.0/);\n"
    "processed into SMILES chunks, packed arrays, RDKit binary molecules and ground-truth match lists.\n"
    "Bundle edits relative to the commit (home-directory defaults and author metadata removed):\n" + json.dumps(edits, indent=1) + "\n")
# refuse home paths, user names and e-mail addresses in any text file (SMILES, packed and binary data are not text of ours)
BAD = re.compile(rb"/home/[A-Za-z0-9_.-]+|/mnt/[a-z]/|[Pp]eiye|\bpyl\b|\bPyl\b|[A-Za-z0-9._%+-]+@(gmail|outlook|hotmail|qq|163)\.com")
found = []
for root, _, files in os.walk(S):
    for fn in files:
        f = os.path.join(root, fn); rel = os.path.relpath(f, S)
        if rel.startswith("data/") or rel.endswith((".npz", ".npy")) or rel == "experiments/exp-008/cloud/build_bundle.py":
            continue
        for m in BAD.finditer(open(f, "rb").read()):
            found.append((rel, m.group(0).decode(errors="replace")))
os.remove(os.path.join(S, "experiments/exp-008/cloud/build_bundle.py"))     # holds the search patterns; not needed on the instance
assert not found, "personal data or home paths in the bundle: %s" % found[:20]
sums = []
for root, _, files in os.walk(S):
    for fn in files:
        f = os.path.join(root, fn); h = hashlib.sha256()
        with open(f, "rb") as fh:
            for b in iter(lambda: fh.read(1 << 22), b""):
                h.update(b)
        sums.append((os.path.relpath(f, S), h.hexdigest()))
text = "".join("%s  %s\n" % (h, p) for p, h in sorted(sums))
open(os.path.join(S, "SHA256SUMS"), "w").write(text)
os.makedirs(a.out, exist_ok=True); tar = os.path.join(a.out, NAME + ".tar.gz")
raw = sum(os.path.getsize(os.path.join(r, f)) for r, _, fs in os.walk(S) for f in fs)


def anonymous(ti):
    ti.uid = ti.gid = 0; ti.uname = ti.gname = ""; return ti


with tarfile.open(tar, "w:gz", compresslevel=4) as t:
    t.add(S, arcname=NAME, filter=anonymous)
h = hashlib.sha256()
with open(tar, "rb") as fh:
    for b in iter(lambda: fh.read(1 << 22), b""):
        h.update(b)
open(tar + ".sha256", "w").write("%s  %s\n" % (h.hexdigest(), os.path.basename(tar)))
if a.list:
    open(a.list, "w").write("# %s  (the bundle tarball)\n" % open(tar + ".sha256").read().strip() + text)
shutil.rmtree(tmp)
print(json.dumps(dict(bundle=tar, sha256=h.hexdigest(), bytes=os.path.getsize(tar), unpacked_bytes=raw, files=len(sums), commit=sha)))
