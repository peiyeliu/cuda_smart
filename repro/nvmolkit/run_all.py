"""Run every nvMolKit reproducer in a fresh interpreter (python -I) and compare with the stored expected output (version line ignored).
Needs rdkit, nvmolkit (tested with 0.7.0) and a CUDA GPU. These are DRAFT reproducers for upstream issue texts; nothing is filed or posted.
usage: python run_all.py [--update]    (--update rewrites expected/*.txt from the current run)"""
import glob, os, subprocess, sys
here = os.path.dirname(os.path.abspath(__file__)); upd = "--update" in sys.argv; bad = 0
for f in sorted(glob.glob(os.path.join(here, "*.py"))):
    n = os.path.basename(f)
    if n == "run_all.py": continue
    out = subprocess.run([sys.executable, "-I", f], capture_output=True, text=True).stdout.strip().splitlines(); body = [l for l in out if not l.startswith("rdkit ")]
    ef = os.path.join(here, "expected", n[:-3] + ".txt")
    if upd: os.makedirs(os.path.dirname(ef), exist_ok=True); open(ef, "w").write("\n".join(body) + "\n"); print("updated", n); continue
    exp = open(ef).read().strip().splitlines() if os.path.exists(ef) else None; ok = exp == body; bad += (not ok); print(("OK   " if ok else "DIFF ") + n)
    if not ok: print("   expected:", exp, "\n   observed:", body)
sys.exit(1 if bad else 0)
