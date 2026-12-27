# Pod 2 (A100-SXM4-80GB, EUR-IS-1): cells of record and cells not of record (state 2026-12-22 01:30Z (pod clock; written 01:30Z))


## Cells of record

| Folder | Cell | Arms (repeats: warm-up + timed) | Start - end (UTC) | Of record | Not of record |
|---|---|---|---|---|---|
| `R1b_chembl100k` | chembl100k (100k molecules, union1155) | 20 arms; 3 rows each | 12-21 17:49 - 18:48 | `rdkit_1t` rows 0, 1, 2 only (1 + 2; rep 0 706.6 s) | all other arms (stopped by <coordinator>'s ruling; the stage was not actually ended and ran one more rotation until 18:48:32Z beside R1c) |
| `R1c_chembl100k_19arms` | chembl100k | 19 arms (without `rdkit_1t`), 1 + 7 | 12-21 18:42:38 - 19:33 | reps 1-7 of every arm | rep 0 (warm-up rotation 18:44-18:52:15Z, contaminated by the still-running R1b stage until about 18:49:48Z: rdkit_pool 201.5 s, cpu_d2 3.34, nvmolkit_0.7.0 34.7 ...) |
| `R2_er` | E&R (114,901 molecules x 616 patterns) | 9 arms: rdkit_pool, cpu_d2, nvmolkit_0.8.0/0.7.0, perpair, sharedpred, countfilter, trie, trieonly; 1 + 5 | 12-21 20:08:58 - 20:25:52 | all (0 flagged) | nvMolKit rows stand "labelled": pattern 570 `[HC]=O` lost by the library's default pattern-fingerprint prescreen (see `_shared/libcheck`) |
| `R1g_chemblfull_G` | chemblfull part G (2.85 M x 1155) | gpu_countfilter, gpu_perpair, gpu_perpair0, gpu_sharedpred, gpu_trie, gpu_trieonly, gpu_countfilter_pyfb, gpu_perpair_pyfb; 1 + 5 | 12-21 20:48:27 - 21:06 | all (countfilter 10.24 s) | - |
| `R1i_chemblfull_cpu_d2` | chemblfull | cpu_d2; 1 + 5 | 12-21 21:34:01 - 21:39 | all (35.07 s) | - |
| `R1l_chemblfull_1M_sublib_cpu_d2` | chemblfull, first 1,000,000 molecules (`--max-mols 1000000`) | rdkit_sublib 1 + 2, cpu_d2 1 + 5 | 12-21 22:01:24 - 23:08 | all (sublib 795.3 s median of 775.4 and 815.3; cpu_d2 14.35 s); prefix checks in `NOTE.txt` | - |
| `R1o_chemblfull_nvmk080_alone` | chemblfull (full size, union1155) | nvmolkit_0.8.0 alone, lib/dfs/16384; 1 + 2 | 12-21 23:36:33 - 12-22 00:23:30 | all (match_s median of the two timed 187.7 s; build_s 580/527; load 71/68 s; FN 208) | - |
| `R1p_chemblfull_countfilter_bracket_after` | chemblfull | gpu_countfilter alone; 1 + 5 | 12-22 00:24:19 - 00:27 | all (median 10.30 s vs part G 10.24 s) | - |
| `R1q_common_1M` | chemblfull_common, first 1,000,000 molecules, 1,127 common patterns | nvmolkit_0.8.0, nvmolkit_0.7.0 (1 + 2), gpu_countfilter, gpu_trie, gpu_perpair (1 + 5), interleaved | 12-22 00:31:23 - 01:11:47 (ended ~01:14) | all (nvMolKit 81.44 / 83.95 s; countfilter 3.14, trie 3.60, perpair 9.47); prefix checks passed (rows 0-999,999, 6,809,247 pairs) | - |


## Folders not of record (one line each)

| Folder | Why not of record |
|---|---|
| `R1a_chembl100k_STOPPED_tuned_before_stage3_not_of_record` | stopped by the exactness gate on nvmolkit_0.8.0 rep 0 (10 FN pairs, patterns 829 and 1042); tuned before stage 3 |
| `R1d_chemblfull` | stopped in warm-up on the <coordinator>'s word (cell as configured needed about 6.2 h); no timed row |
| `R1e_chemblfull_no_rdkit_pool` | 15 arms (no rdkit_pool); killed by the memory limit at 19:52:28Z (89.5 GiB after prepare, then OOM); 1 row (cpu_d2 rep 0) |
| `R1f_chemblfull_12arms` | 12 arms; stopped at 20:34:54Z by the watcher at 105.19 GiB during the nvmolkit_0.8.0 warm-up; 1 row (cpu_d2 rep 0). Its "nvMolKit child rss 50.6 GiB" was a reading in the middle of growth (the child needs about 80 GiB, peak 88.7 GiB in R1o) |
| `R1h_chemblfull_C` | cpu_d2 + rdkit_sublib together; stopped 21:33:06Z at 105.27 GiB during the first rdkit_sublib run; 1 row (cpu_d2 rep 0) |
| `R1j_chemblfull_rdkit_sublib` | rdkit_sublib alone at 2.85 M molecules; stopped 21:58:34Z at 105.30 GiB, still growing 3.7 GiB/min (`anon_max.log`): SubstructLibrary with 2.85 M molecules does not fit the 116.4 GiB container; no timed row. R1l is the replacement at 1 M molecules |
| `R1m_chemblfull_N` | part N (nvMolKit x2 + gpu_countfilter); stopped 23:21:52Z at 105.68 GiB during the nvmolkit_0.8.0 first run (parent 26.7 GiB + child growing); no timed row. Its child was not killed by the stop (orphan) |
| `R1n_contaminated_by_R1m_orphan` | first alone-test of nvmolkit_0.8.0, started at 23:26:32Z while R1m's orphaned `nvmolkit_run` child (about 55 GiB) was still resident; the watcher stop (23:27:16Z, 105.60 GiB) is that sum; its own child's growth was logged in `orphan_child_rss.log` (79.5 GiB at 23:33:48Z, 80.1 at 23:36:05Z, GPU idle); no timed row. R1o is the clean rerun |

## Suite defect found today (for the run summary)
A stop (`detach.sh stop`, or the watcher's TERM) does not end the stage's child processes: R1b ran a further rotation for about 6 minutes after its stop (beside R1c), and `nvmolkit_run` children survive a watcher stop. From 23:26Z the rule is: after every stop kill the children, then check no stray process, cgroup anon near 0 and GPU memory 0 before the next start. At the starts of R2_er, R1g, R1i, R1l, R1o, R1p and R1q the cgroup anon was 0.05-0.35 GiB and the GPU idle (first lines of `memory.jsonl` and `nvidia-smi.csv`).
