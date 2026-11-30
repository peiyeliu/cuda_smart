"""exp-007 C1: RDKit single-process time for a deterministic sample of the >256-atom molecules x the 1155 patterns (extrapolated to all 3,299 by molecule count)."""
import csv, glob, pickle, time, json, os
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
qs = [Chem.MolFromSmarts(r["smarts"]) for r in csv.DictReader(open("experiments/exp-001/catalogs/union.csv"))]
ms = []
for f in sorted(glob.glob("data/chembl36/chunks/chunk_*.pkl")):
    for b in pickle.load(open(f, "rb"))[1]:
        m = Chem.Mol(b)
        if m.GetNumAtoms() > 256: ms.append(m)
print(len(ms), flush=True); samp = ms[::16]; t0 = time.perf_counter(); h = 0
for m in samp: h += sum(m.HasSubstructMatch(q) for q in qs)
t = time.perf_counter() - t0
r = dict(n_all=len(ms), n_sample=len(samp), sample_s=t, extrapolated_all_s_single_process=t * len(ms) / len(samp), hits_sample=h)
print(json.dumps(r)); json.dump(r, open(os.path.join(os.environ.get("JOB_OUT", "."), "c1_rdkit_time.json"), "w"))
