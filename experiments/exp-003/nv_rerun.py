"""T6 same-day nvMolKit re-run: wraps exp-001 nv_bench.main but writes into research/results/exp-003/nv (exp-001 results stay untouched)."""
import os, sys
sys.path.insert(0, "experiments/exp-001")
import nv_bench as nb
nb.RES = os.path.join(nb.ROOT, os.environ.get("NV_RES", "research/results/exp-003/T6_nv"))
os.makedirs(nb.RES, exist_ok=True)
nb.main()
