"""Does RDKit's pattern fingerprint prescreen lose true hits on h patterns? usage: python rdkit_patternfp_check.py EDGE_SMI [N=10000]
RDKit calls: Chem.MolFromSmiles(smi); q=Chem.MolFromSmarts(s); (i) mol.HasSubstructMatch(q) [defaults];
(ii) rdSubstructLibrary.SubstructLibrary(MolHolder(), PatternHolder()) filled with AddMol(mol), lib.GetMatches(q, maxResults=len(mols), numThreads=-1) [PatternHolder default fingerprint, 2048 bits];
(iii) fq=Chem.PatternFingerprint(q); fm=Chem.PatternFingerprint(mol) (fpSize 2048 default), true hit lost if not DataStructs.AllProbeBitsMatch(fq, fm)."""
import sys, json
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import rdSubstructLibrary as SL
smi = [l.split()[0] for l in open(sys.argv[1])]
N = int(sys.argv[2]) if len(sys.argv) > 2 else 10000
mols = [m for m in (Chem.MolFromSmiles(s) for s in smi[:N]) if m is not None]
lib = SL.SubstructLibrary(SL.MolHolder(), SL.PatternHolder())
for m in mols: lib.AddMol(m)
fps = [Chem.PatternFingerprint(m) for m in mols]
out = dict(rdkit=rdBase.rdkitVersion, n_lines=N, n_mols=len(mols), fp_bits=fps[0].GetNumBits(), queries={})
for s in ["[h3C]", "[h0c]", "[h1;c]", "[CH3]"]:
    q = Chem.MolFromSmarts(s); hits = [i for i, m in enumerate(mols) if m.HasSubstructMatch(q)]
    sub = set(lib.GetMatches(q, maxResults=len(mols), numThreads=-1)); fq = Chem.PatternFingerprint(q)
    lost = [i for i in hits if not DataStructs.AllProbeBitsMatch(fq, fps[i])]
    ex = None
    if lost:
        i = lost[0]; miss = sorted(set(fq.GetOnBits()) - set(fps[i].GetOnBits())); ex = dict(mol_index=i, smiles=Chem.MolToSmiles(mols[i]), missing_query_bits=miss, query_on_bits=len(list(fq.GetOnBits())))
    out["queries"][s] = dict(has_substruct_match=len(hits), substruct_library_pattern_holder=len(sub), true_hits_failing_fp_subset=len(lost), library_vs_hasmatch_equal=sub == set(hits), example=ex)
print(json.dumps(out, indent=1))
