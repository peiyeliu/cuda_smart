"""exp-010 smoke test of the adapters: first N molecules of a SMILES list, library vs our engines (not a cited result).
usage (env cs_exp010, repo root): python experiments/exp-010/adapters_smoke.py N [workload ...]"""
import os, pickle, sys, time
sys.path[:0] = ["python", "experiments/exp-010"]
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
from adapters import get

if __name__ == "__main__":
    N = int(sys.argv[1]); keys = sys.argv[2:] or ["w1a", "w1b", "w1b_default", "w2", "nc"]
    smi = [l.split()[0] for l in open("tests/data/chembl36_sample1000.smi") if not l.startswith("#")]
    if N > len(smi):          # more than the 1,000 molecules shipped with the tests: needs the prepared ChEMBL chunks (data/scripts)
        first = pickle.load(open("data/chembl36/chunks/chunk_000.pkl", "rb"))
        smi = [Chem.MolToSmiles(Chem.Mol(b)) for b in first[1][:N]]
    smi = smi[:N]; failed = []
    for k in keys:
        A = get(k); items = A.items(smi if k not in ("w1a", "w1b", "w1b_default") else smi[:-2] + ["not_a_smiles", "C" * 300])
        t = time.time(); ref = A.library(items, n_jobs=22); tl = time.time() - t
        for backend in ("cpu", "cuda"):
            t = time.time()
            with A.matcher(backend, procs=22) as m:
                outs = list(A.run([items], m)); tg = time.time() - t
                nd, pos = A.n_differences(ref, outs[0])
                S = m.stats
                print(k, backend, "N", len(items), "M", m.M, "diff", nd, pos[:5], "digest_equal", A.digest(ref) == A.digest(outs[0]),
                      "lib %.1fs ours %.1fs compile %.1fs" % (tl, tg, m.compile_s), "rdkit_pat", len(m.rdkit_patterns), "sub", m.n_sub,
                      "esc", S["escaped_pairs"], "rdkit_mols", S["rdkit_mols"], "relaunch", S["relaunch_coo"], S["relaunch_esc"], flush=True)
                failed.extend([(k, backend)] if nd or A.digest(ref) != A.digest(outs[0]) else [])
                if k.startswith("w1b"):
                    c = m.pack(A.smiles(items)); w = A.run_corpus(items, c, m)
                    print(k, backend, "warm diff", A.n_differences(ref, w)[0], A.digest(w) == A.digest(ref))
                    failed.extend([(k, backend, "warm")] if A.digest(w) != A.digest(ref) else [])
    sys.exit("SMOKE FAILED %s" % failed if failed else print("SMOKE PASSED"))
