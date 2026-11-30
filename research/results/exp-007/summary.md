# exp-007 summary (<worker-2> GPU side; post-hoc extensions, no existing verdict changes; branch `exp-007`)
Details: `step0.md`, `A/summary.md`, `B/summary.md`, `C/summary.md`, `coo_audit.md`, `escape_audit.md`; E&R correction: `research/results/exp-005/ER_session2/summary.md`. C2 (end-to-end pipeline, pack-worker sweep) is <worker-1>'s and not covered here.
## Outcome sentences (per the pre-registered rules; label "post-hoc extension (exp-007)")
- **A (job exp-007-20261124-081946-3wew; gates 0/0, 100k + full):** on full ChEMBL (1155 patterns) deduplicating predicates and environments alone gives **3.22×** [3.00, 3.34] on GPU, leaf sharing a further **1.11×** [1.07, 1.19]; total 3.57× (exp-005 S: 3.53×). CPU bracket 2.1×–6.4× reported next to it. The merged effect includes the smaller predicate matrix (918 vs 14,625 rows).
- **B (jobs oxwu 100k; js46/15m6/qq0u full; gates 0/0 by checksum):** pool of 7,605 public patterns, GPU scope up to 7,595; d2 scales **sub-linearly with the grouped split (β = 0.76, 3-point fit on full ChEMBL; naive split 0.88)**; the advantage over a0′ holds and grows (a0′/d2 2.19 → 3.42 from 1,155 to 7,595 patterns); the grouped split is faster than naive by 22% (d2) at 7.6k and is adopted as default. Splitting overhead (rows) 1.10 grouped vs 1.59 naive at 7.6k. Limits that force splitting: 1,280 patterns per sub-catalog (trie bitset), K ≤ 1,000 bits.
- **C1 (job exp-007-20261124-112646-bl7f):** all 3,299 ChEMBL molecules with 257–780 heavy atoms × 1155 patterns answered on GPU with 0 FP / 0 FN (global-memory tile kernel, W = 8/16); 6.6 s on the GPU vs ≈ 63 s for one RDKit process (≈ 4 s with the 16-process pool it would replace) → exact, not faster than the fallback pool; default only if C2 end-to-end is not slower (decision pending C2).
## Bugs found and disclosed (none changes an archived exp-001…006 result except E&R timings)
1. `match_coo` buffer (16 pairs/molecule) → kernel silently re-launched when hits/molecule > 16: affects the **archived E&R GPU timings (≈ 2× too high)**, fuzz wall_s, and early exp-007 B sessions; ChEMBL/ZINC unaffected (`coo_audit.md`; E&R correction re-run done).
2. Escape list cap 2^20 per launch → silent false negatives in one exp-007 arm (caught by the gate); no archived result affected (`escape_audit.md`).
3. Kernel limit kMaxSteps = 32 not enforced by the compiler (a0′ false positives at K=2000 before patterns > 32 steps were routed to RDKit); archived catalogs ≤ 29 steps.
4. DFS matched-atom stack `uint8_t` breaks for > 256 atoms (fixed with a `uint16_t` stack in the new kernel only).
5. Static limits made explicit: launcher errors for K > 1024 / > 1,280 trie patterns (previously silent out-of-bounds).
## Not done
nvMolKit descriptive runs at K ∈ {1155, 5000} on 100k; full-ChEMBL B at K = 2000/5000; paper-facing text (<worker-W>). GPU hours used ≈ 3.5 (A 0.3, B ≈ 2.2 incl. superseded sessions, C1 < 0.1, E&R session 0.4, audits/tests the rest).
## Where the code is
`csrc/cuda/arm_a.cu` (modes 12 b2-nodedup-sl, 13 b2-big), `python/cuda_smarts/{split.py,gpu.py,pipeline.py}`, `experiments/exp-007/` (drivers `run_A.sh`, `run_B.sh`, `run_er_session2.sh`, `c1_gate.py`, `coo_audit.py`, `t_pipeline.py`), tests `tests/gpu/test_{gpu_exactness,split}.py`.

## Provenance (checked 2026-11-25; no new runs)
All jobs ran from dirty working trees (`jobrunner` snapshots). For every file a job used (`csrc/cuda/arm_a.cu`, `python/cuda_smarts/{gpu,pipeline,split,exactness,compile,compile2,pack,_native}.py`, `experiments/exp-007/{t_pipeline,mk_masks,run_*,c1_gate,c1_rdkit_time,coo_audit}.*`, plus `experiments/exp-005/{er_baseline,nv_er}.py` and `experiments/exp-004/cpu_pipeline.py` for h2c2) the blob in `refs/jobrunner/jobs/<job>` was compared with the blob committed on branch `exp-007` (script: `git rev-parse <ref>:<file>` vs `HEAD:<file>` and every earlier commit of the file). **In every case the snapshot file is byte-identical to a committed version — nothing a job ran existed only in the working tree.** Files that differ from today's HEAD were later edited (listed).
| job (exp-007-20261124-…) | what | snapshot ref (short) | files ≠ HEAD → committed version equal to the snapshot |
|---|---|---|---|
| 081946-3wew | A session | e84f8b32aa | arm_a.cu, gpu.py, t_pipeline.py = 59a39c0; pipeline.py = 5f5f8e7 (all later edited: modes 12/13, hint, sink); run_A.sh = HEAD |
| 112646-bl7f | C1 gate (valid run, after the uint16 stack fix) | 650f6476b3 | gpu.py = 999d338; arm_a.cu, pack.py, c1_gate.py = HEAD |
| 112815-79es | C1 RDKit timing | ad8efbc4f0 | = HEAD |
| 142936-js46 | full K=1155 | bf92c3c0ea | gpu.py = 999d338 (before the COO hint; K=1155 never re-launched); rest = HEAD |
| 145930-oxwu | 100k B session | 9cf5a3eb18 | gpu.py = 3e7694f (COO hint); rest = HEAD |
| 152142-15m6 | full K=3000 | 8b2b354272 | gpu.py = 3db2a12 (hint + env switch); rest = HEAD |
| 183246-qq0u | full K=7605 (valid) | c028a93ed8 | **all = HEAD** (includes the escape-list fix, commit 5d6ccf4) |
| 150539-zhib / 150615-972y | COO audit / E&R old-vs-new buffer | efd0d719c2 / 7261e38e7b | gpu.py = 3e7694f / 3db2a12 (before the escape fix); rest = HEAD |
| exp-005-…181241-h2c2 | E&R correction re-run (ER_session2) | e7b624b6da | gpu.py = 3db2a12; arm_a.cu, pipeline.py, t_pipeline.py, run_er_session2.sh, er_baseline.py, nv_er.py, cpu_pipeline.py = HEAD |
Not in git by design: split-catalog npz files (`data/exp007/cat/`, rebuilt by `experiments/exp-007/build_split.py` after commit 999d338/BMAX change; statistics in `B_split_stats.json`), ground-truth files (`data/exp007/gt/`, <worker-1>, checksums in `catalogs/README.md`), packed ChEMBL/E&R data (`data/scripts`). Differences between snapshots and HEAD that could matter: for the valid B sessions only `gpu.py` escape-list handling (5d6ccf4) postdates oxwu/js46/15m6; no escape count in those sessions exceeded the old cap (max 357,694 per run, cap 1,048,576 per launch), so their outputs are unaffected.
