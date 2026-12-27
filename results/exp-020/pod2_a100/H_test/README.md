# h test, nvMolKit 0.8.0 (and 0.7.0 on the 10,000-molecule set), run on the A100 pod 2026-12-22

Code: `experiments/exp-020/h_test/` (`h_test.py`: three molecules; `h_test_edge.py`: edge-case molecules from SMILES, direct nvMolKit calls, library with the pattern prescreen OFF, and raw). Molecules are parsed once with RDKit and handed to both.

| file | what |
|---|---|
| `h_test_0.8.0.json` | CC, c1ccccc1N, [2H]CC x 7 patterns: RDKit / lib / raw |
| `h_test_edge_0_8_0.json`, `h_test_edge_0_7_0.json` | first 10,000 edge molecules, 6 patterns (identical for both versions) |
| `h_test_edge_all_0_8_0.json` | all 99,999 edge molecules, with FN per 10,000-molecule block, example SMILES, feature shares |
| `suite_path/` | the suite's own `nvmolkit_run.py` (lib, default pattern prescreen) with and without the molecule cache, raw, and `nvmolkit_run_nofp.py` (lib, prescreen off), first 10,000 edge molecules, 3 patterns |

Results (pairs found for [h3C] on the first 10,000 molecules; RDKit 6,416): direct lib without prescreen 6,414 (FN 2, FP 0); raw 6,414; suite lib with prescreen 1,491 with and without the molecule cache; suite lib without prescreen 6,414 (cache on and off); suite raw 6,414. [h0c]: RDKit 4,199; 4,200 (direct, raw, no prescreen); 1,038 (suite lib, prescreen). On all 99,999 molecules, direct: [h3C] RDKit 72,144, nvMolKit 71,967 (FN 178, FP 1), [h0c] FP 9, [h1;c] FN 8, [CH3] exact. nvMolKit disagrees with RDKit on [H1;h0] (RDKit 266 hits, nvMolKit 52,755) and [#7;h2&C] (RDKit 0, nvMolKit 76,744), both interfaces.

Reading (not tested further): the misses of the library with the default pattern prescreen on h patterns are the prescreen's (the prescreen is off in `nvmolkit_run_nofp.py` and in raw); the few direct misses are molecules with explicit [H] atoms or explicit-H atoms with no-implicit flags.

## Exact calls and the default of the prescreen flag

Read on the pod with `inspect.signature` (installed packages, 2026-12-22):
- nvmolkit 0.7.0: `SubstructLibrary.__init__ (self, config: 'SubstructSearchConfig | None' = None, usePatternFingerprints: 'bool' = True) -> 'None'`
- nvmolkit 0.8.0: `SubstructLibrary.__init__ (self, config: 'SubstructSearchConfig | None' = None, usePatternFingerprints: 'bool' = True)  -> 'None'`
(the same lines are in `research/results/exp-020/pod2_a100/_shared/` signatures files of the libcheck, `signatures_0_7_0.txt`, `signatures_0_8_0.txt`, if present there.) So the `True` the suite passes in `SubstructLibrary(cfg, True)` (nvmolkit_run.py line 197) is nvMolKit's own default in both versions; `docstring` search for "ingerprint" finds nothing.

| case | constructor / call | [h3C] pairs, first 10,000 edge molecules (RDKit 6,416) |
|---|---|---|
| suite lib, default prescreen, molecule cache off or on | `SubstructLibrary(SubstructSearchConfig(batchSize=16384, algorithm=dfs), True)`, `addMols`, `finalize`, `getMatches(query)` | 1,491 and 1,491 |
| suite lib, prescreen off (`nvmolkit_run_nofp.py`), cache off or on | `SubstructLibrary(cfg, False)`, same calls | 6,414 and 6,414 |
| suite raw, cache off or on | `hasSubstructMatch(mols, queries, cfg)` in blocks of 100,000 | 6,414 and 6,414 |
| direct script `h_test_edge.py` | `SubstructLibrary(SubstructSearchConfig(), False)`; raw `hasSubstructMatch(mols, [q], SubstructSearchConfig())` | 6,414 (FN 2, FP 0) |
Three-molecule example (`h_test_0.8.0.json`): CC, c1ccccc1N, [2H]CC: identical to RDKit on every h and H pattern except `[#7;h2&C]`, which nvMolKit matches on `[2H]CC` (lib and raw) while RDKit does not.
