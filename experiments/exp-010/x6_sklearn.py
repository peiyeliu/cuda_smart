#!/usr/bin/env python
"""exp-010 X6: the Klekota-Roth transformer inside an sklearn Pipeline gives identical features with our matcher (10k ChEMBL, no accuracy / time numbers)."""
import json, os, sys, warnings; warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path[:0] = [os.path.join(ROOT, "python"), HERE]
os.environ.setdefault("CUDA_SMARTS_NATIVE", "1")
import numpy as np
from rdkit import RDLogger; RDLogger.DisableLog("rdApp.*")
from sklearn.pipeline import Pipeline
from sklearn.feature_selection import VarianceThreshold
from skfp.fingerprints import KlekotaRothFingerprint
from adapters import get

class CudaKlekotaRoth(KlekotaRothFingerprint):
    """scikit-fingerprints transformer interface; transform() answered by the W2 adapter + cuda_smarts"""
    def transform(self, X, copy=False):
        A = get("w2")
        with A.matcher("cuda", procs=4) as m: return np.concatenate(list(A.run([list(X)], m)))

def main():
    s = [l.split()[0] for l in open("data/exp010/corpus/perm1_100k.smi")][:10000]
    out = {}
    for name, fp in (("library", KlekotaRothFingerprint(n_jobs=4)), ("ours", CudaKlekotaRoth())):
        p = Pipeline([("fp", fp), ("select", VarianceThreshold())])
        X = fp.fit(s).transform(s); Z = p.fit_transform(s); Z2 = p.transform(s[:500]); out[name] = (X, Z, Z2)
    diff = {k: int(a.shape != b.shape or (a != b).sum()) for k, a, b in zip(("features", "pipeline_fit_transform", "pipeline_transform_500"), out["library"], out["ours"])}
    X, Z, _ = out["ours"]; r = dict(n=len(s), shape=list(X.shape), selected_shape=list(Z.shape), dtype=str(X.dtype), differences=diff, bits_set=int(X.sum()))
    print(r); json.dump(r, open(os.path.join(os.environ.get("JOB_OUT", "."), "x6.json"), "w"), indent=1)
    sys.exit(0 if not any(diff.values()) else 1)

if __name__ == "__main__": main()
