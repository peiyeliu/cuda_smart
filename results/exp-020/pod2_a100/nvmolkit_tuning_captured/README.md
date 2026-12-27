# A100 nvMolKit tuning rows (copy from the session log, not the pod's files)

The pod's tuning files (`out/run1/tune/*/results.jsonl`, `tuning_table.csv`) were not synced, and the pod and its volume are deleted. These are the lines that commands on the pod printed during the tuning (A100, 2026-12-21, 100k ChEMBL tuning sample of seed 1, 1,155 patterns, molecule cache on), copied by a script (kept with the working records) from the log of the session that ran the pod. Nothing was retyped or recomputed. Numbers are what the pod printed; fields a command cut off are missing.

- `captured_output.txt`: the printed lines, grouped by session-log line and time. The first two blocks (15:24 and 15:30) are from an earlier start with the molecule cache off, which was discarded and not used for the choice.
- `tuning_rows.csv`: one row per configuration and version. `median_s`, `runs`, `false_pos`, `false_neg` come from the table the choice script printed (`summary_log_line`). `runs_with_answers_recorded` counts the runs whose answer fingerprint was kept (1 in stage 1, where the re-run for fingerprints was one run). `row_*` are from the tuner's own CSV rows where one was printed; `row_wall_all_s` is the list of timed runs where the line held it.

Stages: 1 = dfs and gsi, `lib` and `raw`, batch 4,096; 2 = dfs/lib, batch 1,024 and 16,384; 3 = dfs/lib, batch 32,768. Chosen for both versions: dfs, lib, 16,384. Every configuration had the same answers (false positives 0, false negatives 4 on this sample).

At batch 4,096, `raw` (the `HasSubstructMatch` interface) took 15.10 s against 7.44 s for `lib` (version 0.7.0, 2.0 times) and 15.15 against 7.28 s (0.8.0, 2.1 times). Each value is the median of three timed runs after a warm-up. The `lib` time leaves out the library build; the `raw` time includes the conversion of the molecules.
