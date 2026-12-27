# Run summary: exp-020, Pod 4 (H100 session 1, replacement pod <pod>)

- **Goal:** exp-020 plan v4 + review "H100 session 1 projection" and its later rulings: setup and gates, tuning, H2 block, R1 chemblfull, R3 sizes, R6 rounds, R4, on a healthy H100 SXM (the first pod was thermally throttled: `../pod3_h100s1/`, evidence only).
- **What ran (all TIMING cells with the 1 s nvidia-smi log; thermal bit at any idle: none):**
  - Thermal gate 18:35-18:40Z: PASS (last 90 s 0 bad-bit samples, tmax 40 C, SM clock 1980 MHz constant, 21 rows exact, 0 flagged). Attempt 0 had no tuned.json (harness, no load ran): `rc4/gate_load_attempt0_nofile`.
  - Gates: 661 passed, 14 skipped, 1 failed (the known git-pack test); memcheck 0 errors; long-launch passed; preflight rc 0.
  - Tuning, 13 arms, per-arm GPU log: 0 thermal samples, tmax 36-41 C. `rc4/tuned.json`: one entry per arm, tuned once on chembl_100k_seed1 with union1155 and applied unchanged at every size (arms of `_a128` use the base arm's entry): perpair 1000/8, perpair_pyfb 3000/8, perpair0 1000/4, perpair0_pyfb 1000/4, perpair_base 1000/8, perpair_base_pyfb 3000/8, perpair0_base 1000/4, perpair0_base_pyfb 1000/4, countfilter 3000/4, countfilter_pyfb 3000/4, sharedpred 1000/4, trie 3000/8, trieonly 1000/8 (budget/warps).
  - H2 block 19:19-20:01Z (18 arms, 1+5, chembl_full x union1155, 108 rows): all exact, 0 flagged, 31-42 C. h2_verdict: ratio 1.85, band "clear" (reference gpu_perpair0 16.70 s vs +CountFilter native 9.03 s; Python-fallback countfilter 7.75 s, ratio 2.15). <coordinator> accepted it. `rc4/h2/fallback_vs_tuning.csv` explains the fallback-molecule counts by the tuned budget.
  - R1 chemblfull (5 arms, 1+5, 20:03-20:14Z): all exact, 0 flagged (`rc4/r1`).
  - R3 small sizes (5 arms, 1+5, 20:44-20:59Z): n300, n600, union1155, 30 rows each, exact, 0 flagged.
  - R3 size_n7605: the five-arm cell (default mode) died at 20:33Z at the sampler stop (each arm stays resident ~41.5 GiB; five arms need ~250 GiB > L): 4 warm-up rows only, NOT A RESULT (`rc4/n7605/STOPPED_BY_GUARD.txt`). Then, by <coordinator>'s ruling, two three-arm cells (1+5, sampler stop 210 GiB): cell A (perpair, countfilter, trie) 21:01:48-21:55:46Z; cell B (sharedpred, trieonly, countfilter) 21:56-22:43Z; both 18 rows exact, 0 flagged, peak anon 179.2 / 177.9 GiB (76.7 / 76.1% of L). Labels (<coordinator>): wall ratios only within a cell, kernel_ms across cells; countfilter median 121.86 s (A) vs 112.86 s (B), 7.4%, with identical kernel_ms (24731 vs 24885): host CPU speed, not an effect.
  - R3 size_n3000: the five-arm cell was stopped at 22:52Z after two warm-ups by the <coordinator>'s memory rule (increment 40.7 GiB per arm, projected round-1 anon 230 GiB > 185): `rc4/n3000_5arm_stopped` (NOT OF RECORD). Three arms (perpair, countfilter, trie), 1+5, 22:52:07-23:14:22Z: 18 rows exact, 0 flagged, peak anon 160.6 GiB (68.7% of L). sharedpred and trieonly at 3,000 patterns: cut for memory.
  - R6 rounds_chembl gpu_trie at 1+3 (labelled; the plan says 1+5), 23:16:17-23:49:34Z: warm-up 378 s, repeats 366/390/390 s, exact, 0 flagged, anon share 21%.
  - R4 cold_w1a: CUT. First start (23:51Z) omitted `--pod-cap-hours/--pod-start-utc` (exit 2, nothing ran: `rc4/r4_attempt0_missing_flags`); second start exited 8 before timing: the harness arms need the pinned exp-010 environment (datamol, CS_EXP010_PYTHON) and exp-010 pattern files, not set up on this pod (`rc4/r4`, CUT_NOTE.txt).
  - Cut for time/memory/environment: big_chemblfull, n5000, ladder, rounds_zinc, R4, sharedpred/trieonly at n3000, R6 at 1+5.
- **Results:** per-cell numbers in `summary.md` and `metrics.json`; every timed row is exact with 0 flagged rows; GPU 27-41 C at 1980 MHz in all cells, throttle_mask only 0/1 (idle bit).
- **Fallback molecules per run:** n7605 2.861M (countfilter, trie), 2.867-2.868M (perpair, sharedpred, trieonly); n3000 2.861M (countfilter, trie), 2.868M (perpair); cpu per molecule 0.52-0.59 ms (n7605), 0.22 ms (n3000). Fallback-only pattern counts per catalog size: computed locally after the pod is deleted (addendum below).

## Where each artifact lives

| Artifact | Location | Notes |
|---|---|---|
| Metrics, logs, gate logs, tuning tables, pod-environment.txt, per-cell folders | `research/results/exp-020/pod4_h100s1b/rc4/` and hf://buckets/<hf-user>/cuda-smarts/research/results/exp-020/pod4_h100s1b/rc4 | 252 files, 46 MB on the pod; token scan clean |
| Summary, metrics | `summary.md`, `metrics.json` (this folder) | |
| Scripts | `research/results/exp-020/h100_session_scripts/` | also in the bucket `exp-020/h100s1_scripts` |
| Split script, seed, manifest | `experiments/splits/` (unchanged) | seed 42 |
| Raw data, processed data, weights | not backed up, nothing new | data and truth were on the pod container disk only |
| Checkpoints | none | |

## Checklist

- [x] Metrics, logs and plots are synced to the local repo (4 MB); no raw data, datasets or weights copied.
- [x] Split script, seed and manifest: unchanged, no new split.
- [x] Weights and new datasets: none created, nothing to push.
- [x] No checkpoints; selection cache and truth on the pod container disk are disposable.
- [x] Raw data: unchanged (volume copies, checksums verified in setup).
- [x] No token or key in any file (scan before every sync; last scan clean).
- [x] Pod deleted 2026-12-22T00:02:56Z on the <coordinator>'s word; list-pods shows only the A100 pod <pod>; volume <volume> untouched.
- Not of record, kept with notes: `rc4/n7605` (five-arm, died at guard), `rc4/n3000_5arm_stopped`, `rc4/r4` (R4 cut, CUT_NOTE.txt), `rc4/r4_attempt0_missing_flags`, `rc4/gate_load_attempt0_nofile`.

## Addendum


2026-12-22 (local, CPU only, after the pod was deleted): fallback-only patterns per catalog size = patterns the compiled CUDA path cannot answer (`Matcher.rdkit_patterns` with backend cuda; python/ and csrc/ identical to rc4 d7b4bb70, checked with git diff). Script `fallback_only_counts.py`, output `fallback_only_counts.json` (pattern file checksums inside; n300, n600, n3000, n7605 match configs/datasets.json):

| Catalog | patterns | fallback-only | GPU-answerable |
|---|---|---|---|
| n300 | 300 | 0 | 300 |
| n600 | 600 | 0 | 600 |
| union1155 | 1155 | 0 | 1155 |
| n3000 | 3000 | 3 | 2997 |
| n7605 | 7605 | 10 | 7595 |

So from 3,000 patterns on, every molecule also runs the fallback for these patterns (n_mols = 2,854,800; fallback molecules per run at n3000/n7605 are 2.861M = every molecule plus ~6.1k escape molecules); at 1,155 patterns and below the fallback only handles the step-budget escapes and molecules outside the packed format.

