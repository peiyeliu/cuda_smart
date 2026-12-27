# Run summary: exp-020, Pod 3 (H100 session 1), first attempt (FAILED: thermally throttled GPU; nothing of record for timing)

- **Goal:** exp-020 plan v4 + review "H100 session 1 projection": setup and gates, tuning, H2 block (18 arms, 1+5, full ChEMBL), then R1/R3/R6/R4 cells on an H100 SXM.
- **What ran:** setup + rc4 tests (59 passed + the known git test failure); full tests 661 passed, 14 skipped, 1 failed (the known git pack test); memcheck 712 launches, 0 errors; long-launch test passed; preflight rc 0. Tuning of 13 arms (out/rc4/tune/, tuned.json); no nvidia-smi log during tuning. H2 block started 17:29Z, stopped by the <coordinator> at 18:22Z (SIGTERM, exit 143) with 120 result rows.
- **Finding (why it stopped):** the GPU was thermally throttled. 111 of 120 rows are flagged (throttle_mask 32 in 86 rows, 104 in 24, 33 in 1; 9 unflagged), and the suite's retry ran most repeats twice. The 1 s log (h2/gpu_smi.csv, 3,183 samples): reason 0x20 (SW thermal slowdown) in 2,502 samples, 0x68 in 31 and 0x48 in 2 (HW thermal), 0x01 (idle) 264, none 384; temperature 56-91 C; SM clock 345-1980 MHz. nvidia-smi -q lifetime counters: SW thermal slowdown 860,114 s, HW thermal slowdown 26,175 s. Idle after the stop: 64 C, 87 W, reason 0x01. Details, UUID and host: h2/THERMAL.txt.
- **Results:** none usable for timing (H1, H2). All 120 rows are exact (ok True, no disagreement), max anon after a run 83.5 GiB (36% of L). Tuned picks (budget/warps) were chosen on an unmonitored, probably throttled GPU: suspect, to be redone on the replacement pod. Gates and exactness stand as recorded.

## Where each artifact lives

| Artifact | Location | Notes |
|---|---|---|
| Metrics, logs, gate logs, tuning tables, thermal record, pod-environment.txt, scripts | `research/results/exp-020/pod3_h100s1/rc4/` and hf://buckets/<hf-user>/cuda-smarts/research/results/exp-020/pod3_h100s1/rc4 | token scan: no hits |
| Split script, seed, manifest | `experiments/splits/` (not changed) | seed 42 |
| Raw data, processed data, weights | not backed up / not created | data copies were on the pod disk only |
| Checkpoints | none | |

## Checklist

- [x] Metrics, logs and plots synced to the local repo (1.2 MB); no raw data, datasets or weights copied.
- [x] Split script, seed and manifest: unchanged, nothing new (no new split).
- [x] Weights and new datasets: none created.
- [x] No checkpoints; the pod's copies of data, truth and the selection cache were disposable.
- [x] Raw data: unchanged (volume copies).
- [x] No token or key in any file (scan before every sync).
- [x] Pod deleted (<coordinator>'s word, 18:2xZ); list-pods shows only the A100 pod <pod>; the shared volume <volume> is untouched.
