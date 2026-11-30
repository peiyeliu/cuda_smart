"""Hand-built catalog smoke test for arm (a): patterns written directly in INTERFACE.md step format, vs RDKit."""
import sys, numpy as np
sys.path.insert(0, "python")
from rdkit import Chem
from cuda_smarts import pack, gpu
INS, STEP, BACK = gpu.INSTR, gpu.STEP, gpu.BACK
def prog(*ins):   # (op, prim, lo, hi)
    a = np.zeros(len(ins) + 1, INS); a["op"][:len(ins)] = [i[0] for i in ins]; a["prim"][:len(ins)] = [i[1] for i in ins]
    a["lo"][:len(ins)] = [i[2] for i in ins]; a["hi"][:len(ins)] = [i[3] for i in ins]; return a   # trailing END
Z = lambda z: (1, 1, z, z)
preds = [prog(Z(7)),                                   # 0: N
         prog(Z(6)),                                   # 1: C
         prog(Z(8)),                                   # 2: O
         prog(Z(6), (1, 2, 1, 1), (2, 0, 0, 0)),       # 3: aromatic C  (AND)
         prog(Z(6), (6, 0, 0, 0)[:1] + (0,) + (0, 0)) if False else prog(Z(6), (6, 0, 0, 0)),  # placeholder (overwritten below)
         ]
preds[4] = prog(Z(6), (6, 0, 0, 0))                    # 4: C & REC(env 0) -- env id in lo; fix below
preds[4]["lo"][1] = 0
SINGLE = (1 << 0) | (1 << 5); ARO = (1 << 3) | (1 << 8); ANY = sum(1 << c for c in range(10))
def steps(*ss):   # (pred, parent, bond, [backs])
    st, bk = [], []
    for pr, par, bond, backs in ss:
        st.append((pr, par, len(backs), bond, 0)); bk += backs
    return np.array(st, STEP), np.array(bk, BACK) if bk else np.zeros(0, BACK)
pats = {  # smarts-equivalent
    "[#7]": steps((0, -1, 0, [])),
    "[#6]-[#8]": steps((1, -1, 0, []), (2, 0, SINGLE, [])),
    "c:c:c": steps((3, -1, 0, []), (3, 0, ARO, []), (3, 1, ARO, [])),
    "[#6]~[#6]~[#6]~[#6]~[#6]~[#6] ring: C1CCCCC1-ish via back": steps((1, -1, 0, []), (1, 0, ANY, []), (1, 1, ANY, []), (1, 2, ANY, []), (1, 3, ANY, []), (1, 4, ANY, [(0, 0, ANY)])),
    "[#6;$([#6]-[#8])]": steps((4, -1, 0, [])),
    "C.O (disconnected)": steps((1, -1, 0, []), (2, -1, 0, [])),
}
rdk = {"[#7]": "[#7]", "[#6]-[#8]": "[#6]-[#8]", "c:c:c": "c:c:c", "[#6]~[#6]~[#6]~[#6]~[#6]~[#6] ring: C1CCCCC1-ish via back": "[#6]1~[#6]~[#6]~[#6]~[#6]~[#6]~1",
       "[#6;$([#6]-[#8])]": "[#6;$([#6]-[#8])]", "C.O (disconnected)": "[#6].[#8]"}
# fix back bond field (other, pad, bond): back tuple order
names = list(pats)
allsteps = [], []; offs = [0]; bk_all = []
st_list = []; back_off = 0
for nme in names:
    st, bk = pats[nme]; st = st.copy()
    for i in range(len(st)):
        if st["n_back"][i]: st["back_off"][i] = back_off + 0
    back_off += len(bk); bk_all.append(bk); st_list.append(st); offs.append(offs[-1] + len(st))
steps_arr = np.concatenate(st_list); back_arr = np.concatenate(bk_all) if bk_all else np.zeros(0, BACK)
code = np.concatenate(preds); poff = np.zeros(len(preds) + 1, np.int32); poff[1:] = np.cumsum([len(p) for p in preds])
env_steps, _ = steps((2, -1, 0, []), (1, 0, SINGLE, [])) if False else steps((1, -1, 0, []), (2, 0, SINGLE, []))
cat = dict(supported=np.ones(len(names), np.uint8), pred_off=poff, pred_code=code, steps=steps_arr, back=back_arr, pat_step_off=np.array(offs, np.int32),
           rec_steps=env_steps, rec_back=np.zeros(0, BACK), rec_step_off=np.array([0, len(env_steps)], np.int32), rec_order=np.array([0]))
import os
smi = os.environ.get("SMI","CCO,c1ccccc1,CCN,OCC=O,C1CCCCC1,CC,O,C,c1ccc2ccccc2c1,CC(=O)Oc1ccccc1C(=O)O,N#CC,C[C@H](N)C(=O)O").split(",")
mols = [Chem.MolFromSmiles(s) for s in smi]
pk = pack.pack_mols(mols, 1); pk.update(W=1, n_mols=len(mols), n_atoms=len(pk["atoms"]))
G = gpu.GpuCatalog(cat); ch = gpu.GpuChunk(pk)
hits, esc, tm, k = gpu.match(G, ch)
print("esc", k, "ms", tm, "hits shape", hits.shape)
bad = 0
for j, nme in enumerate(names):
    q = Chem.MolFromSmarts(rdk[nme])
    for i, m in enumerate(mols):
        g = int((hits[i, j >> 5] >> (j & 31)) & 1); r = int(m.HasSubstructMatch(q))
        if g != r: bad += 1; print("MISMATCH", nme, smi[i], "gpu", g, "rdkit", r)
print("mismatches", bad)
