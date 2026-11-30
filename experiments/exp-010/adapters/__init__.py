"""exp-010 WP-B: the four public data-preparation steps with our matcher in place of their substructure search.

    sys.path: <repo>/python and <repo>/experiments/exp-010 ; env cs_exp010 ; cwd = repo root
    from adapters import get
    A = get("w2")                                  # "w1a" | "w1b" | "w1b_default" | "w2" | "nc"
    with A.matcher("cuda", procs=22) as m:
        for out in A.run(chunks, m): digest = A.digest(out)          # chunks: iterable of item lists
    ref = A.library(items, n_jobs=22)              # the library as shipped (arm L)
    out = A.consume(items, matrix, extra)          # the shared consume step (arm P uses it with its own matrix; extra = [A.extra_fn(mol) or None])
items: SMILES strings; for w1b* (SMILES, name) pairs (use A.items(smiles, names))."""
from .common import Adapter, get, WORKLOADS
