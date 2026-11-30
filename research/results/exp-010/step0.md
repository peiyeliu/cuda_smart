# exp-010 Step 0 — fixed facts (<worker-2>; branch `exp-010-apps`; plan with clarifications C1, C2). Fixed before any timing session.

## 1. Environment
Separate conda env `cs_exp010` (<coordinator> decision: `cuda_smart` is not modified). Python **3.13.18** (earlier experiments: 3.14.10; scikit-fingerprints declares < 3.14);
rdkit 2026.03.6, numpy 2.5.5, pandas 3.1.1, scipy 1.18.1 as in `cuda_smart`; medchem 2.1.1 (= git ea1fada, sources diffed), datamol 0.13.0,
rd_filters @11a3b31, scikit-fingerprints @db5504a (installed `--no-deps`: it declares rdkit <= 2026.3.5, so `pip check` reports that bound),
scikit-learn 1.9.1, joblib 1.6.0. `experiments/exp-010/requirements.txt` + `requirements.freeze.txt`. Every arm of a session uses this one env.
Machine: `os.cpu_count()` = 24 (medchem `n_jobs=-1` therefore starts 24 processes); jobrunner jobs reserve 22; all other arms use 22.
CPU engine built with `CUDA_SMARTS_NATIVE=1` (as in the research timings); nvcc from env `cs_build`.

## 2. Licences
`licences.md`. No pattern file committed; `fetch_patterns.py` / `fetch_talus.py` + checksums.

## 3. Configurations and pattern counts as loaded
| set | configuration | patterns | unique strings |
|---|---|---|---|
| W1a | medchem `CommonAlertsFilters`, all 23 alert sets passed explicitly (C1; constructor default = BMS only, 180) | 2458 | 2240 |
| W1b | rd_filters, all 8 rule sets enabled through `rules.json`: BMS 180, Dundee 105, Glaxo 55, Inpharmatica 91, LINT 57, MLSMR 116, PAINS 481, SureChEMBL 166 (all max=0) + the 6 property filters as shipped | 1251 | 1139 |
| W1b-default | rd_filters shipped `rules.json` (Inpharmatica only) + property filters; informative, no verdict | 91 | 91 |
| W2 | skfp `KlekotaRothFingerprint` (binary). At db5504a it walks a SMARTS tree with atom-count requirements; our arms and P use the flat SMARTS of `get_feature_names_out()` plus the adapter's requirement filter | 4860 | 4860 |
| NC | RDKit `Fragments.fns` (FragmentDescriptors.csv), binarised; no entry excluded | 85 | 84 |
| Laggner (M sweep) | skfp `SMARTS_InteLigand.txt`; entry 298 (multi-component salt rule, computed by skfp itself) is not a SMARTS and is left out | 306 | 305 |
All counts equal the plan's expectations. M-sweep union: first occurrence of each SMARTS string over medchem, rdfilters_all, klekota_roth, laggner, fr; nested subsets = first M of `default_rng(0).permutation`.

## 4. Engine limits (`step0_limits.py` -> `step0_limits.json`; public API: compile_v2 + grouped split, freq = {})
Limits per sub-catalog: K <= 1000 predicate bits, <= 1280 supported patterns, predicate+environment rows <= 1300, <= 32 steps, <= 64 environments/pattern.
| set | patterns | to RDKit (reason) | sub-catalogs | max K | max K+R | max patterns | max env |
|---|---|---|---|---|---|---|---|
| medchem | 2458 | 28 (26 > 32 steps, 1 bond stereo, 1 other compiler rejection) | 3 | 693 | 1300 | 1280 | 63 |
| rdfilters_all | 1251 | 25 (> 32 steps) | 1 | 530 | 867 | 1226 | 61 |
| rdfilters_default | 91 | 0 | 1 | 96 | 122 | 91 | 5 |
| klekota_roth | 4860 | 2 (> 32 steps) | 4 | 32 | 32 | 1280 | 0 |
| fr | 85 | 0 | 1 | 109 | 177 | 85 | 9 |
| laggner | 306 | 5 | 1 | 289 | 459 | 301 | 13 |
Run-time counters in every G/CE row (`stats`): sub_catalog_passes, relaunch_esc, relaunch_coo, escaped_pairs, rdkit_pairs, rdkit_mols (> 256 atoms -> RDKit).
COO pair-count hint and grow-and-relaunch are on (default `esc_cap` 2^20; smoke: ~100 escapes per 50k molecules, a few COO relaunches for KR).
Tests `tests/gpu/test_exp010_limits.py`: **11/11 pass** (limits per set; K = 1025 split, unsplit launch errors; > 32 steps -> RDKit; forced escape and COO relaunch on 10k ChEMBL: 0 differences).

## 5. Molecule construction (`step0_molprep.py`, 100k ChEMBL)
medchem `dm.to_mol`, rd_filters / fr_ `MolFromSmiles`, skfp `ensure_mols` give the same canonical SMILES, atom count and packed arrays as `MolFromSmiles`: **0 differences** (0 invalid). Adapters nevertheless build molecules with the library's own function.

## 6. Settings chosen on the 100k seed-1 sample — job `exp-010-20261126-163617-ejc7` (rules `step0_pick.py`) -> `experiments/exp-010/step0_config.json`
Median wall s (one 100k chunk; pack tasks / P: 3 / 2 runs, L: 1 run).
| setting | candidates -> wall s | chosen |
|---|---|---|
| pack tasks per chunk (arm G only, sum over w1a, w1b, w2, nc) | 4: 77.7; 8: 58.5; 16: 42.5 | **16** (upper end of the allowed set; not extended) |
| workers of arm P (per workload) | w1a 16/19/22: 105.9/88.8/79.5; w1b 44.5/38.4/34.8; w1b_default 5.9/5.4/5.0; w2 137.2/116.4/102.4; nc 2.7/2.4/2.3 | **22** everywhere |
| medchem `batch_size` of arm L(W1a) (L's own throughput, C2) | 100: 155.1; 200: 148.4; 500: 150.7; 1000: 152.1; 2000: 163.4 | **200** (flat 200-1000) |
| medchem default `batch_size=None`, 4k molecules, informative, no S | 169.6 s (about 24 molecules/s) | — |
In the tuning job the output digests of arm L were identical for all five batch sizes, and G and P digests agreed for every workload on the 100k sample (X0 additionally compares default vs batched on 300 molecules). No other library showed such a pathology on this sample.

## 7. Warm policies (H6d): `experiments/exp-010/policies.json`, session order
pol1 Inpharmatica 91 (shipped default); pol2 PAINS 481; pol3 BMS+Dundee+Glaxo 340; pol4 BMS 180; pol5 Dundee 105; pol6 Glaxo 55; pol7 SureChEMBL 166; pol8 MLSMR 116; pol9 LINT+Inpharmatica+PAINS 629; pol10 all 8 = 1251.
"Cold cost of one policy" = G cold on pol1 (the smallest-cost choice for the first policy, so the 1/4 criterion is not eased).

## 8. Harness definitions
- Headline `wall_s` = fresh process (spawn to exit) **minus the time spent digesting outputs for validation** (both stored: `proc_wall_s`, `digest_s_total`). Same rule for every arm.
- X3 in-process = second call in the same process (`in_process_wall_s`); fresh = process wall without the second call.
- CPU seconds = process tree (sampled + rusage); memory = peak sum of RSS and of PSS over the tree.
- Quiet check: no other *running* jobrunner job at start (abort) and every 5 min (session marked not quiet).
- Input: `data/exp010/corpus/*.smi` (`make_corpus.py`, checksums): the 12 ChEMBL chunks of 250k (2,854,800 molecules; the 15 unparsable rows are not in them), ZINC-10M in 40 chunks, edge100k as SMILES (1 molecule does not re-parse).
- Job manifests read "dirty" because of untracked non-code files that were in the tree before exp-010 (.tool/, data/edge, older results); for every cited job the diff must touch no file under `experiments/ python/ csrc/ tests/`.

## 9. talus (arm T, X1b; timebox 4 h, used about 0.5 h)
PyPI `talus` is an unrelated package. A. Dalke's talus (hg.sr.ht/~dalke/talus, rev dfc18f8914fa, LGPL) ships its generated KR fingerprinter (`kr_filtered_atomtypes.py`), so nothing is built. Its 4860 key SMARTS are **identical strings, bit for bit**, to skfp's. Its output equals flat `HasSubstructMatch`: on 10k ChEMBL it differs from skfp in 17 cells of 3 deuterated molecules (all skfp 0 / talus 1), exactly the cells where flat matching differs from skfp. T runs as talus is (no skfp requirement filter); a digest difference is recorded, not a session failure.
