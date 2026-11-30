# exp-011 Step 0: environment (<worker-1>)

## Environment `cs_v5` (new; `cuda_smart` and `cs_exp010` not modified)
- conda-forge: Python 3.13.18, `rdkit` / `librdkit` / `librdkit-dev` 2026.03.6, `libboost` / `libboost-devel` / `libboost-headers` 1.90.0, `gxx` 15.3.0.
  conda-forge has a 2026.03.6 build with headers for Python 3.13, so the fallback of plan Step 0 item 3 was not needed.
- pip (`--no-deps`): every package of `experiments/exp-010/requirements.freeze.txt` except the pip `rdkit` wheel; all versions equal the freeze
  (medchem 2.1.1, rd_filters 11a3b31, scikit-fingerprints db5504a, datamol 0.13.0). numpy 2.5.5, pandas 3.1.1.
- Files: `experiments/exp-011/{environment.yml, conda-explicit.txt, requirements.pip.txt, requirements.freeze.txt}`.
- RDKit version string: `2026.03.6` (`rdBase.rdkitVersion`).
- `pip check`: one line, `scikit-fingerprints 0.0.0 has requirement rdkit<=2026.3.5,>=2023.9.6, but you have rdkit 2026.3.6.` (the same bound exp-010 reported).
- Compilers: CPU engine built by the system g++ 13.3.0 with the exp-010 flags (`CUDA_SMARTS_NATIVE=1`; the cached library is keyed by source and flags);
  CUDA library by nvcc of `cs_build`; native packer by the environment's `x86_64-conda-linux-gnu-g++` against the environment's RDKit.

## H6a digests with the Python packer: **passed** (job exp-011-20261128-221205-be2n, snapshot c784880)
40 / 40 comparisons equal the X0 references (job exp-010-20261126-174739-7l3v): W1a, W1b, W1b-default, W2, NC x {edge100k, ChEMBL chunk 000 (250k)}
x {G, CE-d2, CE-c2, library as shipped}. Rows: `exp-011-20261128-221205-be2n/step0_digests.jsonl`.

## Task-size rule of the native path: **22 threads, 4 tasks per chunk** (job exp-011-20261129-012323-e2fl, snapshot 25a9581)
Chosen on the seed-1 100k sample (`perm1_100k`) by our own throughput only (no baseline was run), before any timed corpus was used.
Grid: threads {16, 19, 22} x tasks per chunk {4, 8, 16, 32}; fresh process per run, 1 warm-up + 2, W1a, W1b, W2, 1155 union x {G_new, CE_new};
score = geometric mean of wall / best wall of that workload and arm (`tune.json`). All settings gave identical digests per workload.

| threads \ tasks | 4 | 8 | 16 | 32 |
|---|---|---|---|---|
| 16 | 1.0502 | 1.0676 | 1.0950 | 1.1474 |
| 19 | 1.0328 | 1.0419 | 1.0956 | 1.1372 |
| 22 | 1.0312 | 1.0402 | 1.0909 | 1.1362 |

Median wall s at 22 threads:

| workload | arm | 4 | 8 | 16 | 32 |
|---|---|---|---|---|---|
| w1a | G_new | 7.87 | 8.29 | 8.69 | 9.34 |
| w1a | CE_new | 8.27 | 8.46 | 9.30 | 9.97 |
| w1b | G_new | 13.09 | 12.76 | 12.82 | 12.61 |
| w1b | CE_new | 13.25 | 12.45 | 12.46 | 12.29 |
| w2 | G_new | 11.87 | 11.96 | 11.71 | 11.97 |
| w2 | CE_new | 11.65 | 11.33 | 11.71 | 11.87 |
| u1155 | G_new | 3.33 | 3.49 | 3.86 | 4.28 |
| u1155 | CE_new | 2.85 | 3.01 | 3.39 | 3.66 |

Limits: the sample is one 100k chunk, so "tasks per chunk" is applied to 250k chunks with tasks 2.5 times as large; the best and the next settings
differ by < 1%, and W1b alone would prefer 32 tasks. The old-packer arms keep the exp-010 setting (16 tasks, 22 processes). The CPU engine on the
native path uses the same 22 threads and runs in the packer thread after packing (no concurrent OpenMP teams).

## Timed-session settings
`experiments/exp-011/step0_config.json`: CPU-engine variant per workload fixed from exp-010 (W1a, W1b, W1b-default, NC: cpu-c2; W2: cpu-d2, 139.25 vs
139.27 s; 1155 union and PAINS: cpu-c2, M = 1155 of the M sweep, job exp-010-20261127-122009-imsm). Anchors: W1a P, W1b L (+ P-ee), W1b-default P, W2 L, NC P.

## Addendum 2026-11-29 (clarification C2): tune job e2fl ran with a defect for W1b
e2fl measured the native path while the Python extras (rd_filters descriptors) of one native task were a single pool task (fixed in eb1a383,
found in the killed X1a' job exp-011-20261129-083034-s4ua). Its W1b values above are not cited. The <worker-P>'s ruling: the rule **22 threads x 4 tasks
per chunk stays, no re-tune** (recomputed by the <worker-P> from `e2fl/tune.json` without W1b, 22 x 4 is still first: score 1.011; next 19 x 4 1.019,
22 x 8 1.038). The extras split (one subtask per pool worker, ceil(len / procs)) is a fixed derived rule, the same for G_new and CE_new.

