"""T1 data prep: pack the seed-1 100k sample (disjoint from seed-0) with the same packer, and derive the <=128-atom path directory (W=1/2 files only; W=4 molecules join the fallback set)."""
import os, sys, glob, subprocess, shutil, numpy as np
PY = sys.executable; sel = "data/chembl36/chunks/subsample100k_seed1_idx.npy"; out = "data/chembl36/packed256_seed1"; o128 = "data/chembl36/packed_seed1_128"
subprocess.run([PY, "experiments/exp-003/pack_all.py", "--procs", "8", "--out", out, "--sel", sel], check=True, stdout=subprocess.DEVNULL)
os.makedirs(o128, exist_ok=True); fb = list(np.load(f"{out}/fallback_idx.npy"))
sys.path.insert(0, "src"); from cspk.pack import read_cspk
for f in sorted(glob.glob(f"{out}/chunk_*.cspk")):
    if f.endswith("_W4.cspk"): fb += read_cspk(f)["mol_gid"].tolist()
    else:
        d = f"{o128}/{os.path.basename(f)}"
        if not os.path.exists(d): os.symlink(os.path.join(os.environ.get("REPO", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))), f), d)
np.save(f"{o128}/fallback_idx.npy", np.array(sorted(fb), np.int64)); print("seed1 packed:", len(glob.glob(out + "/*.cspk")), "files; <=256 fallback", len(np.load(f"{out}/fallback_idx.npy")), "<=128 fallback", len(fb))
