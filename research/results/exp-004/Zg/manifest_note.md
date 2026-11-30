# Zg run note (job exp-004-20261122-031145-tgad, <worker-2>)
- Script experiments/exp-004/run_zg.sh at commit 30fb271 (+ uncommitted run_zg.sh changes snapshotted by the runner); all processes pinned with `taskset -c 0-15` (main, fallback pool, nvMolKit); GPU 1.
- **Concurrent job:** <worker-1>'s R1-PAINS single-core RDKit baseline (job exp-004-20261122-031136-nfz9) runs pinned to core 21 at the same time (agreed schedule); cores 16–20 idle. Timings may be perturbed by shared memory bandwidth / package power (GPU is power-capped anyway, see clocks).
- Config picks are the ChEMBL seed-0 picks (c2 3e2/w8, d2 1e3/w8, a0' 1e3/w4), not tuned on ZINC; H0 pipeline (device compaction, blob-store fallback), streamed memmap chunks (no merging), 1+3 repetitions; exactness vs R3 GT on the warm-up repetition.
- nvMolKit 0.7.0 lib DFS b4096, 250k-molecule libraries streamed (as exp-001 full-ChEMBL mode), repeats 3 (+1 warm-up) for PAINS, 2 (+1) for 1127.
