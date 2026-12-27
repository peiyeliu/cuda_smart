#!/usr/bin/env python
"""Code bundle in, small results out, with SHA-256 manifests. The target is a local folder or a private Hugging Face location (token from the environment).
  transfer.py pack   --src DIR --out BUNDLE_DIR [--max-mb 50] [--commit ID] [--allow-dirty]
                                                                  copies files (no weights, pickles or files over --max-mb), writes the file COMMIT (the commit that is packed) and MANIFEST.json.
                                                                  DIR a git checkout: the commit is HEAD, and a dirty tree (changed or untracked files) is refused unless --allow-dirty (then COMMIT says <id>-dirty).
                                                                  DIR not a git checkout (an exported tree): --commit ID is required, or DIR already holds a COMMIT file. Otherwise pack refuses.
  transfer.py verify --bundle DIR                                 checks every file against MANIFEST.json (exit 1 on a changed or missing byte)
  transfer.py push   --src DIR --to PATH_OR_hf://<repo>/<prefix>  local folder: copy + verify;  hf://: `hf buckets sync` (needs HF_TOKEN, not printed)
  transfer.py pull   --from PATH_OR_hf://... --dst DIR            the reverse, then verify"""
import argparse, json, os, shutil, subprocess, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import sha256_file  # noqa: E402

SKIP = (".pt", ".pth", ".ckpt", ".bin", ".pkl", ".pickle", ".safetensors")


def files(src, max_mb):
    for d, dn, fs in os.walk(src):
        dn[:] = [x for x in dn if x not in (".git", "__pycache__")]
        for f in sorted(fs):
            p = os.path.join(d, f)
            if f == "MANIFEST.json" or f.endswith(SKIP) or os.path.getsize(p) > max_mb * 2 ** 20:
                continue
            yield os.path.relpath(p, src)


def pack(src, out, max_mb=50):
    os.makedirs(out, exist_ok=True); man = {}
    for rel in files(src, max_mb):
        dst = os.path.join(out, rel); os.makedirs(os.path.dirname(dst), exist_ok=True); shutil.copy2(os.path.join(src, rel), dst); man[rel] = sha256_file(dst)
    json.dump(man, open(os.path.join(out, "MANIFEST.json"), "w"), indent=1, sort_keys=True); return man


def packed_commit(src, commit=None, allow_dirty=False):
    """the commit id written into the bundle's COMMIT file; raises ValueError when it cannot be told or the tree is dirty"""
    if commit: return commit.strip()
    g = lambda *a: subprocess.run(["git", "-C", src, *a], capture_output=True, text=True)
    top = g("rev-parse", "--show-toplevel")
    if top.returncode == 0 and os.path.realpath(top.stdout.strip()) == os.path.realpath(src):
        head = g("rev-parse", "HEAD").stdout.strip()
        if not head: raise ValueError("git rev-parse HEAD failed in %s" % src)
        dirty = g("status", "--porcelain").stdout.strip()
        if dirty and not allow_dirty:
            raise ValueError("the tree has uncommitted or untracked changes (%d paths); commit them or pass --allow-dirty:\n%s" % (len(dirty.splitlines()), "\n".join(dirty.splitlines()[:10])))
        return head + ("-dirty" if dirty else "")
    f = os.path.join(src, "COMMIT")
    if os.path.exists(f) and open(f).read().strip(): return open(f).read().strip()
    raise ValueError("%s is not the top of a git checkout and has no COMMIT file: pass --commit ID" % src)


def pack_code(src, out, max_mb=50, commit=None, allow_dirty=False):
    """pack a code tree and put its commit in out/COMMIT (written before the manifest, so the manifest covers it)"""
    c = packed_commit(src, commit, allow_dirty); man = pack(src, out, max_mb)
    open(os.path.join(out, "COMMIT"), "w").write(c + "\n"); man["COMMIT"] = sha256_file(os.path.join(out, "COMMIT"))
    json.dump(man, open(os.path.join(out, "MANIFEST.json"), "w"), indent=1, sort_keys=True); return man, c


def verify(bundle):
    man = json.load(open(os.path.join(bundle, "MANIFEST.json"))); bad = []
    for rel, sha in man.items():
        p = os.path.join(bundle, rel)
        if not os.path.exists(p): bad.append((rel, "missing"))
        elif sha256_file(p) != sha: bad.append((rel, "changed"))
    return bad


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("cmd", choices=["pack", "verify", "push", "pull"])
    ap.add_argument("--src"); ap.add_argument("--out"); ap.add_argument("--bundle"); ap.add_argument("--to"); ap.add_argument("--from", dest="frm"); ap.add_argument("--dst"); ap.add_argument("--commit"); ap.add_argument("--allow-dirty", action="store_true"); ap.add_argument("--max-mb", type=float, default=50)
    a = ap.parse_args()
    if a.cmd == "pack":
        try: man, c = pack_code(a.src, a.out, a.max_mb, a.commit, a.allow_dirty)
        except ValueError as e: sys.exit("pack: %s" % e)
        print("packed %d files, commit %s" % (len(man), c))
    elif a.cmd == "verify":
        bad = verify(a.bundle); print("verify: %s" % ("OK" if not bad else bad)); sys.exit(1 if bad else 0)
    elif a.cmd in ("push", "pull"):
        a_from, a_to = (a.src, a.to) if a.cmd == "push" else (a.frm, a.dst)
        if a_to.startswith("hf://") or a_from.startswith("hf://"):
            if not os.environ.get("HF_TOKEN"): sys.exit("HF_TOKEN is not set (it is read from the environment and never printed)")
            r = subprocess.run(["hf", "buckets", "sync", a_from, a_to] + sum([["--exclude", "*" + s] for s in SKIP], []))
            sys.exit(r.returncode)
        if a.cmd == "push":
            pack(a_from, a_to, a.max_mb); bad = verify(a_to)
        else:
            shutil.copytree(a_from, a_to, dirs_exist_ok=True); bad = verify(a_to)
        print("%s: %s" % (a.cmd, "OK" if not bad else bad)); sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
