# exp-002 CPU side: X1, X2, X4, X7 (<worker-1>)
Code commit base e453112 (+ scripts in experiments/exp-002/, src/cspk/). Raw numbers: metrics_x.json.

| exp | result |
|---|---|
| X1 packer validation | **0 mismatches** over 2,838,907 mols / 85.6M atoms, all 16 atom fields + adjacency, independent RDKit accessors (x1_validation.json; job bz4v). Full pack: 2,786,517 W1 + 52,390 W2 mols; 15,893 fallback (oversize -> RDKit CPU path). |
| X2 compiler | 1155/1155 patterns supported; trie saves 21.9% (fixed order) / 28.9% (greedy) of predicate work (trie_stats.json, coverage.md). |
| Compiler+packer end-to-end | Python reference matcher on compiled catalog vs RDKit GT, 953 mols x 1155 patterns: **0 FP, 0 FN** (job hn9n). |
| X4 metamorphic (RDKit side) | 10k mols x 1155 patterns, 3 variants (2 random-SMILES reparse, 1 atom permutation): **0 hit changes** (only_orig=0, only_variant=0 for all); 69,882 hit pairs; 0 reparse failures. Variant blobs in data/chembl36/x4/variants.pkl are ready to run through the GPU matcher / nvMolKit (`x4_metamorphic.py compare`); this run covers the RDKit reference only. |
| X7 pack cost (100k, 1 warmup + 3 timed, quiet machine, job 4b97) | 1 proc: 27.1 s median (std 0.4) = 0.271 ms/mol (3,693 mol/s). 22 procs: 12.86 s (std 0.04) = 0.129 ms/mol (7,778 mol/s). |

## Notes
- X7 scales only 2.1x on 22 procs: the driver is not fully parallel (serial pickle load of chunks, size_class pass and result concatenation/IO run in the parent, and a Pool is spawned per chunk/width). Packing cost is thus a conservative upper bound; 0.13 ms/mol (22 procs) vs RDKit R1 3.2 ms/mol (1 proc); combine with <worker-2> GPU timings for the end-to-end H4 figure.
- The full-ChEMBL pack (job o8gu, 4 procs, nice 19, 263 s) and X1 validation (bz4v), and the cross-check ran niced while exp-001 clean R1 timing was running; they are non-timing results. X7 was run alone.
- Not done here: X4 on the GPU matcher / nvMolKit (<worker-2> or follow-up; inputs prepared).
