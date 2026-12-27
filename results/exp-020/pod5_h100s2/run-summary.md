# Run summary: exp-020, H100 session 2 (replication of H2): RAN on the third pod (attempt 2); attempts 0 and 1 failed the thermal gate

  - Same physical card both times: GPU uuid <gpu-C>, serial <gpu-C-serial>, PCI <pci> (`attempt0_identity.txt`, `attempt1_identity.txt`); idle 47-57 C at 345 MHz, 86-91 W (session 1b's pod idled at 27 C, 72 W, and never exceeded 42 C). Clock 1980 MHz held under load, so the damage is the slowdown bit and the flagged rows, not a clock drop.
- **Attempt 2 (probe rule), pod <pod>:** created 14:22:31Z, stopAt 15:34:30Z, a DIFFERENT card (GPU uuid <gpu-D>, serial <gpu-D-serial>, PCI <pci>, idle 26 C). Setup 14:23-14:24Z; thermal gate PASSED 14:30:03Z (tmax 39 C, no bits, clock 1980 MHz dev 0.0%, 21 rows exact, 0 flagged). **18-arm H2 block, 1 warm-up + 5 timed, rc4 d7b4bb70, session 1b tuned.json unchanged, ChEMBL full x union1155, interleaved: 14:30:39Z - 15:08:55Z**, 0 flagged rows, all arms exact, no memory pressure. Folder `s2c/` (gate_load*, h2/R/summary.json, results.jsonl, pod-environment.txt, attempt2_identity.txt). A short memcheck was not repeated on this pod (setup preflight only; the same rc4 binaries and card type passed memcheck on attempt 0, 0 errors).
- **H2 figures (this session's own reference, medians of n=5, seconds):** reference arm = fastest of the eight candidates = gpu_perpair0 16.46 (min 16.30, max 16.74); gpu_countfilter native 7.96 (7.30-8.38), ratio reference / countfilter **2.07**; gpu_countfilter_pyfb 7.41 (6.94-8.10), ratio **2.22**. Session 1b: 16.70 vs 9.03, ratio 1.85, pyfb 7.75, ratio 2.15. Verdict bands applied by <coordinator>/<coordinator> from summary.json (not computed here). Times of the two sessions are not pooled.

## Where each artifact lives

| Artifact | Location | Notes |
|---|---|---|
| Gate evidence (verdict, summary, 1 s nvidia-smi log, rows, watcher log, pod environment, identity) | `research/results/exp-020/pod5_h100s2/gate_failed_1/`, `gate_failed_2/` and hf://buckets/<hf-user>/cuda-smarts/research/results/exp-020/pod5_h100s2 | small files, token scan clean |
| Notebook entries | `research/notebook/cuda-smarts-exp-020-20261222-120724.md`, `...-121928.md` | |
| Raw data, datasets, weights | none new; nothing copied locally | volume <volume> untouched except `pods/pod4/out/s2`, `out/s2b`, `bundle_s2`, `bundle_s2b` (small) |

## Checklist
- [x] Metrics, logs and plots (gate evidence) are synced to the local repo; no raw data, dataset or weight was copied locally.
- [x] Split script, seed and manifest: no new split (not applicable; seed 42 unchanged).
- [x] Weights and new datasets: none produced; nothing to push.
- [x] No checkpoints; no intermediate files of this session beyond the small output folders on the volume.
- [x] No token or API key in any synced file (scan before each sync printed no hits).
- [x] Pods safe to stop: both deleted, listing empty; the volume stays.

## Attempt 2 closing (added 15:11Z)
- Checklist for attempt 2: metrics/logs synced to the local repo [x] (bucket listing checked: summary.json, summary.csv, results.jsonl, verdict, pod-environment, identity); no split (seed 42, unchanged) [x]; no weights or datasets produced [x]; no checkpoints, no intermediate files beyond small out folders on the volume [x]; token scan clean [x]; pod deleted [x]. The volume <volume> is untouched except small out/ and bundle_ folders.
