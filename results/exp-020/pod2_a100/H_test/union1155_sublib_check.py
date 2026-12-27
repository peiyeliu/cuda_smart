"""HasSubstructMatch vs SubstructLibrary(MolHolder, PatternHolder).GetMatches(maxResults=-1) on ChEMBL 100k seed 0 x union1155 (RDKit only).
usage: python union1155_sublib_check.py CHEMREPS_GZ IDS_TXT UNION_CSV OUT_JSON  (molecules: canonical_smiles of the ids, order of the ids file; parse failures dropped)"""
import sys, csv, gzip, json
from multiprocessing import Pool
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import rdSubstructLibrary as SL
RDLogger.DisableLog("rdApp.*")
gz, idsf, unf, outf = sys.argv[1:5]
ids = [l.strip() for l in open(idsf)]; want = set(ids); smi = {}
with gzip.open(gz, "rt") as f:
    next(f)
    for l in f:
        p = l.split("\t")
        if p[0] in want: smi[p[0]] = p[1]
mols = [m for m in (Chem.MolFromSmiles(smi[i]) for i in ids if i in smi) if m is not None]
pats = [r["smarts"] for r in csv.DictReader(open(unf))]
def one(k):
    q = Chem.MolFromSmarts(pats[k]); return k, [i for i, m in enumerate(mols) if m.HasSubstructMatch(q)]
if __name__ == "__main__":
    with Pool(24) as p: truth = dict(p.map(one, range(len(pats)), chunksize=8))
    lib = SL.SubstructLibrary(SL.MolHolder(), SL.PatternHolder())
    for m in mols: lib.AddMol(m)
    lost = {}
    for k, s in enumerate(pats):
        got = set(lib.GetMatches(Chem.MolFromSmarts(s), maxResults=-1, numThreads=24)); t = set(truth[k])
        if got != t: lost[k] = dict(truth=len(t), library=len(got), missing=len(t - got), extra=len(got - t), smarts=s)
    out = dict(rdkit=rdBase.rdkitVersion, n_mols=len(mols), n_ids=len(ids), n_patterns=len(pats), truth_pairs=sum(len(v) for v in truth.values()), patterns_losing=len(lost), pairs_lost=sum(v["missing"] for v in lost.values()), pairs_extra=sum(v["extra"] for v in lost.values()), patterns=lost)
    json.dump(out, open(outf, "w"), indent=1); print(json.dumps({k: v for k, v in out.items() if k != "patterns"}), [(k, v["missing"], v["smarts"][:60]) for k, v in lost.items()])
