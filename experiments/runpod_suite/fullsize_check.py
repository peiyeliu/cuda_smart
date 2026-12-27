#!/usr/bin/env python
"""Full-size memory and time test of the exactness check (check F3), for Pod 0 after the ground truth is made: it loads the stored truth of the largest cells exactly as a stage does
(truth_store.find_truth), builds a result that looks like an arm's output (the truth in another order, as int32 copies), and runs the warm-up check (full sorted SHA-256) and a repeat check (fingerprint)
on it; for R6 the same with the ten rounds held at once. It records the peak resident memory and the seconds of every step, and a recommended minimum RAM for the GPU pods (MIN_MEM_GB of preflight.sh).
  fullsize_check.py --truth-dir T [--data-dir D] --out OUT.json [--cells R3:size_n7605,R6:rounds_chembl] [--max-mols N --max-patterns N]
The simulated result has the arm's real layout (int64 row / int32 column blocks, joined by arms._join_blocks). Nothing is computed on a GPU and nothing is written but OUT.json. Exit 0 when every comparison of the truth with its reordered copy is equal."""
import argparse, json, os, resource, sys, time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import common as C  # noqa: E402
import run_stage as RS  # noqa: E402


def peak_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576.0   # ru_maxrss is in kB on Linux


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--truth-dir", required=True); ap.add_argument("--data-dir", default=C.DATA); ap.add_argument("--out", required=True)
    ap.add_argument("--cells", default="R3:size_n7605,R6:rounds_chembl"); ap.add_argument("--max-mols", type=int, default=0); ap.add_argument("--max-patterns", type=int, default=0); a = ap.parse_args()
    C.CAP_MOLS, C.CAP_PATS = a.max_mols, a.max_patterns
    stages = json.load(open(os.path.join(HERE, "configs", "stages.json"))); dcfg = json.load(open(os.path.join(HERE, "configs", "datasets.json"))); rep = dict(cells={}, ok=True)
    for sc in a.cells.split(","):
        st, cid = sc.split(":"); cell = next(c for c in stages[st]["cells"] if c["id"] == cid); t0 = time.perf_counter()
        smi, pats, csv_path, key = RS.load_inputs(cell, dcfg, False, a.data_dir)
        trows, tcols = RS.truth_for(smi, pats, csv_path, key, os.path.dirname(os.path.abspath(a.out)), len(pats), a.truth_dir, False); t_truth = time.perf_counter() - t0; peak_truth = peak_gb()
        part_fn, n_parts = (lambda i: (trows, tcols)), 1
        if cell.get("rounds"):
            ids = RS.rounds_spec(cell["rounds"], len(pats), bool(C.CAP_PATS))["ids"]; part_fn, n_parts = RS.rounds_parts(trows, tcols, ids, len(pats)), len(ids)
        ck = RS.Checker(part_fn, n_parts)
        # the arm's output as the library delivers it: blocks of 4 M pairs with int64 rows and int32 columns (12 bytes per pair), in another order (reversed), all rounds alive at once; the arm's finish() joins
        # them into int32 arrays (RoundsArm: one join per round). The peak is taken over the blocks, the join and the checks (the blocks are freed by the join, as in the arm).
        import arms as A
        blocks_per_part = []; BS = 1 << 22
        for i in range(n_parts):
            r, c = part_fn(i); r, c = r[::-1], c[::-1]
            blocks_per_part.append([(r[k:k + BS].astype(np.int64), np.ascontiguousarray(c[k:k + BS])) for k in range(0, len(r), BS)]); del r, c
        peak_blocks = peak_gb(); t = time.perf_counter(); parts = [A._join_blocks(b) for b in blocks_per_part]; join_s = time.perf_counter() - t; del blocks_per_part
        n_pairs = int(sum(len(r) for r, _ in parts)); peak_arm = peak_gb(); steps = dict(join_blocks=dict(seconds=join_s, ok=True, peak_gb_after=peak_arm))
        for name, rep_no in (("warmup_full_sha", 0), ("repeat_fingerprint", 1)):
            t = time.perf_counter(); ok, sha, fp = ck.check(parts, rep_no, None); steps[name] = dict(seconds=time.perf_counter() - t, ok=bool(ok), peak_gb_after=peak_gb()); rep["ok"] &= bool(ok)
        rep["cells"][sc] = dict(molecules=len(smi), patterns=len(pats), truth_pairs=int(len(trows)), result_pairs=n_pairs, load_truth_s=t_truth, peak_gb_after_truth=peak_truth, peak_gb_with_blocks=peak_blocks, peak_gb_with_result=peak_arm, steps=steps, peak_gb=peak_gb())
        print(sc, json.dumps(rep["cells"][sc])); del parts, ck, trows, tcols
    rep["peak_gb"] = peak_gb(); rep["recommended_min_mem_gb"] = int(np.ceil(1.25 * rep["peak_gb"]) + 8)   # the arm's own memory (corpus, GPU staging) comes on top of the comparison: margin of a quarter plus 8 GB
    json.dump(rep, open(a.out, "w"), indent=1); print("peak %.1f GB; MIN_MEM_GB for the GPU pods: %d" % (rep["peak_gb"], rep["recommended_min_mem_gb"]))
    return 0 if rep["ok"] else 3


if __name__ == "__main__":
    sys.exit(main())
