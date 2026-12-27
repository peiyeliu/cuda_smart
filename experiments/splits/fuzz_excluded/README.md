# Fuzz patterns without a ground truth (17)
`ids.txt`: the 17 ids (the `id` column of exp-004's `patterns.tsv.gz`) that exp-004's single definition of the fuzz set excludes
(`research/results/exp-004/fuzz/summary.md`, "Accounting"): 12 from the pre-screen, 5 from the watchdog. 100,000 - 17 = 99,983 patterns.
`prepare_data.py --what fuzz` drops them (exits with an error if this file is missing or its SHA-256 differs from `exclusion_sha256` of `pattern_sets.fuzz_100k` in `configs/datasets.json`)
and writes `fuzz/fuzz_patterns.csv` with the columns `smarts` and `exp004_id`: the row order of the remaining patterns is unchanged and `exp004_id` maps each row back to exp-004's pattern id.
Truth and stage read the same prepared file, by position; a report that maps back to exp-004 uses `exp004_id`.
