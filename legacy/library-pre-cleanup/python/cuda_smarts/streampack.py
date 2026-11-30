"""Pack-to-match streaming (exp-004 H1 end-to-end): pack workers return packed chunks in memory (no .cspk files); generator yields them in chunk order to the GPU pipeline."""
import glob, os, pickle, json, numpy as np
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
from .pack import pack_mols, size_class

def chunk_files(chdir): return sorted(glob.glob(chdir + "/chunk_*.pkl"))
def chunk_bases(chdir):
    idx = chdir + "/chunks_index.json"
    n = json.load(open(idx)) if os.path.exists(idx) else [len(pickle.load(open(c, "rb"))[0]) for c in chunk_files(chdir)]
    return np.concatenate([[0], np.cumsum(n)[:-1]])

def pack_task(t):
    """(chdir, ci, base, sel|None, batch) -> ([(W, packed_dict_with_mol_gid)], fallback gids)"""
    chdir, ci, base, sel, batch = t
    blobs = pickle.load(open(chunk_files(chdir)[ci], "rb"))[1]; gids = np.arange(base, base + len(blobs))
    if sel is not None:
        keep = np.nonzero(np.isin(gids, sel))[0]; gids = gids[keep]; blobs = [blobs[i] for i in keep]
    acc = {1: [], 2: [], 4: []}; fb = []
    for k in range(0, len(blobs), batch):
        mols = [Chem.Mol(b) for b in blobs[k:k + batch]]; g = gids[k:k + batch]; cls = np.array([size_class(m) for m in mols]); fb += g[cls == 0].tolist()
        for W in (1, 2, 4):
            s = np.nonzero(cls == W)[0]
            if len(s): acc[W].append((g[s], pack_mols([mols[i] for i in s], W)))
    out = []
    for W, parts in acc.items():
        if not parts: continue
        off = np.concatenate([[0]] + [np.diff(p[1]["atom_off"]) for p in parts]).cumsum().astype(np.uint32)
        atoms = np.concatenate([q[1]["atoms"] for q in parts]); adj = np.concatenate([q[1]["adj"] for q in parts])
        out.append(dict(W=W, n_mols=len(off) - 1, n_atoms=len(atoms), mol_gid=np.concatenate([q[0] for q in parts]).astype(np.uint32), atom_off=off, atoms=atoms, adj=adj))
    return out, fb
