# exp-020 Pod 2 (A100) summary (this pod only)

Full account: `run-summary.md`; cells of record before the cold-start work: `CELLS_OF_RECORD.md`; all numbers in `metrics.json` (copied from each folder's `summary.json`, timed rows only). Code commits: rc3 ccab8808, rc4 d7b4bb70 (job ids do not apply; cloud pod <pod>, runs by `run_stage.py`, argv in each folder's `manifest.json`).

| Cell (folder) | Result (median s, n, min-max) |
|---|---|
| zinc_1155 (`R2_zinc_1155`) | cpu_d2 76.30 (n 5), gpu_perpair 65.36, gpu_sharedpred 29.63, gpu_countfilter 19.68, gpu_trie 23.36, gpu_trieonly 33.01 |
| zinc_pains (`R2_zinc_pains`) | cpu_d2 27.57, perpair 30.23, sharedpred 12.02, countfilter 5.69, trie 7.85, trieonly 13.57 |
| cold_w1a full size (`R4_cold_w1a_ph2`, `_ph3`) | CE_d2 201.56 (n 3), G 169.55 (n 3), P 2,268.72 (n 2: 2,248.88 and 2,288.56) |
| cold_w1a 100k probes (`R4_cold_w1a/results.jsonl`; rows also in the ph2/ph3 `summary.json`) | L 234.76 (n 3), P 89.97 (n 3), CE_d2 34.22, G 33.36 (n 1) |
| cold_w1b (`R4_cold_w1b`, `R4_cold_w1b_P`) | CE_d2 192.6 (n 2), G 181.2 (n 2), L 625.3 (n 1), P 883.0 (n 1); probes L 21.2, P 34.5 (n 2) |
| cold_w2 (`R4_cold_w2`) | 100k probe only (time): L 72.44, P 123.62 (n 2) |
| audit_zinc (`R8c_audit_zinc`) | nvMolKit 1127 of 1155 patterns answered, FN 502, FP 0; 17,175 true pairs in the 28 rejected patterns |

