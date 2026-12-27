# Experiments of the paper (v0.2.0): where each result is and how to repeat it

The paper's results come in eight groups. The paper prints no experiment labels: E1-E6, E8 and E9 are labels of this repository (there is no E7), used by the procedures, `experiments/experiments.csv` and `results/README.md`. The column "In the paper" says where each group is printed; a group may hold more numbers than the paper prints.

| Label | In the paper | What it shows | Procedure (command, environment, file and field of every number) | Result records (`results/`) | Pinned commit |
|---|---|---|---|---|---|
| E1 | Sections IV-B and IV-C; Tables I and II (ChEMBL blocks); Figure 5; Section V | Full ChEMBL 36 and a 100k sample against 1,155 patterns: baselines incl. nvMolKit 0.8.0 and 0.7.0, five arms, deduplication ablation, fallback comparison (H100, A100, RTX 4090) | `experiments/exp-020-R1/PROCEDURE.md#e1` | `exp-020/pod2_a100/` (R1 cells), `exp-020/pod4_h100s1b/`, `exp-020/pod5_h100s2/` (replication), `exp-020/pod1_4090/R1/`, `exp-020/pod3_h100s1/` (throttled pod, not of record) | `d7b4bb70b94e` |
| E2 | Section IV-C; Table II (ZINC20 and Ehrlich-Rarey blocks); Figure 5 | A sample of 10 M drug-like ZINC20 molecules against PAINS and the 1,155 catalog; Ehrlich and Rarey benchmark | `experiments/exp-020-R2/PROCEDURE.md#e2` | `exp-020/pod2_a100/R2_er`, `R2_zinc_1155`, `R2_zinc_pains` | `d7b4bb70b94e` |
| E3 | Section IV-D; Figure 4; Table III; splitting in Section III-C | Catalog sizes 300 to 7,605 patterns; splitting ablation; kernel time model | `experiments/exp-020-R3/PROCEDURE.md#e3` | `exp-020/pod4_h100s1b/rc4/n*`, `exp-020/pod1_4090/` | `d7b4bb70b94e` |
| E4 | Section IV-E; Table IV; Figure 5 | Cold start from SMILES to output on full ChEMBL with two application filters; 100k probes of a third | `experiments/exp-020-R4/PROCEDURE.md#e4` | `exp-020/pod2_a100/R4_cold_*` | `d7b4bb70b94e` |
| E5 | Section IV-B; Table I (RTX 4090 block) | Portability: subset of E1 and E3 on the RTX 4090 and the H100 | `experiments/exp-020-R5/PROCEDURE.md#e5` | `exp-020/pod1_4090/`, `exp-020/summaries_per_run/` | `d7b4bb70b94e` |
| E6 | not reported in the paper | Warm mode: several rounds with different catalogs on a packed library | `experiments/exp-020-R6/PROCEDURE.md#e6` | `exp-020/pod4_h100s1b/rc4/r6`, `exp-020/pod1_4090/rc3/R6run` | `d7b4bb70b94e` |
| E8 | Section IV-F; Table V | Differential audit of nvMolKit 0.7.0 and 0.8.0 (drug-like ZINC20 sample of 1 M molecules, fixed seed) and fuzzed queries | `experiments/exp-020-R8/PROCEDURE.md#e8` | `exp-020/pod2_a100/R8a_audit_cells`, `R8b_audit_fuzz`, `R8c_audit_zinc`, `exp-004/fuzz/` | `882ead0e0a1a` |
| E9 | Sections I, III and IV-A; Figures 1 and 3 | Catalog and data set statistics (predicate counts, pattern and molecule properties) | `experiments/exp-001-exp-003-statistics-files/PROCEDURE.md#e9` | `exp-001/data_stats.json`, `exp-003/seed1_stats/`, `exp-004/zinc/` | `882ead0e0a1a` |

`experiments/experiments.csv` has one row per label (label, experiment, description, procedure, pinned commit, branch). `results/README.md` lists, for every folder, the labels it backs and what was changed in the records; `results/MANIFEST.sha256` verifies them (`cd results && sha256sum -c MANIFEST.sha256`).

## Reading the records

- **Medians and ranges.** Timing tables of the paper are medians of `median_s` in each cell's `summary.json` (row `<cell>/<arm>`; fields `median_s`, `min_s`, `max_s`, `n`) or `summary.csv`. The warm-up repeat is not in them. Raw rows: `results.jsonl` in the same folder. Which folders are of record: `results/exp-020/pod2_a100/CELLS_OF_RECORD.md` and the procedure of the label.
- **Throttled cells (deviation from the plan).** The plan required a timed cell throttled by the container for more than 1% of its wall time (summed over the cores) to be rerun with fewer threads. These reruns were not made. It concerns all timings of nvMolKit, those of our CPU engine on ChEMBL (the 3.8x at 100k and the 3.4x on full ChEMBL), the cold-start cells (E4) and one RTX 4090 repeat at 7,605 patterns. All H100 cells, both ZINC20 cells and RDKit's library and pool in the warm cells are within the limit. The plan's rule covers the whole cell, so the other arms of these cells were to be rerun as well; their own runs stayed within the limit. After the results were known, we checked the limit for each arm and each timed repeat, without the warm-ups, and we label only the throttled arms. The answers stay valid. The cells are listed in `results/README.md`.
- **Commits.** The pinned commits belong to the development history, which is not part of this repository. The engine code of the pin equals the code of this release (`csrc/`, `python/`, `CMakeLists.txt` differ only in version strings, docstrings and source layout, `release/RELEASE_CHECK_v0.2.0.md`). The benchmark suite files at the pin differ from this tree only by additions of options and analysis scripts; each procedure says which cell ran on which bundle (rc2 `e1496f11` for the RTX 4090 R1 cell, rc3 `ccab8808` for the A100 R1 cells, rc4 `d7b4bb70` otherwise; `csrc/` and `python/` are identical in all three).
- **E8 code references.** E8 audit: pin `882ead0e`. h-primitive and library-versus-raw evidence (`results/exp-020/pod2_a100/H_test/`): scripts at the later commits below, not at the pin, run on the A100; no paper number depends on them, they support the statement on the cause of the misses.

  | Script (`experiments/exp-020/h_test/`) | Added in | Result files it produced (`results/exp-020/pod2_a100/H_test/`) |
  |---|---|---|
  | `h_test.py` | `22469a83` | `h_test_0.8.0.json` |
  | `h_test_edge.py` | `1c0395cc` (first version), `8d12a059` (adds `fn_per_10k_block`) | `h_test_edge_0_8_0.json`, `h_test_edge_0_7_0.json` (no per-block field, the `1c0395cc` form); `h_test_edge_all_0_8_0.json` (with `fn_per_10k_block`, the `8d12a059` form) |

  The two scripts are in this tree as of `8d12a059`. `experiments/exp-020/nv_tune/make_audit_overlay.py` is the same at the pin and in this tree (outputs identical, checked).
- **Records are sanitized** (paths, device identifiers, cost statements, names of internal tools): `results/README.md`. Checksums that appear inside records refer to the original files.
- **Not released:** the raw ChEMBL 36 and ZINC20 files and the model-free data bundles of the pods. Download scripts and checksum manifests are in `data/` and `experiments/splits/`; `experiments/runpod_suite/` holds the suite that ran on the pods.
- **Figures.** `repro/figures/fig_gpu_gain.py` and `repro/figures/fig_sizes.py` redraw the two data figures from `results/` (`python repro/figures/fig_gpu_gain.py`; they also write the plotted values as json).
- **Earlier release.** The experiments of release v0.1.0 (numbered E1-E13 there) and `legacy/` are in the v0.1.0 tag only; no number of the paper comes from them. E-numbers inside the older scripts under `experiments/exp-001` to `exp-004` and `exp-010` belong to that earlier numbering.

## Run on one GPU pod by hand

Each procedure names the environment of its cells (`experiments/exp-020/POD_A100.md` for the A100, the H100 and RTX 4090 sections of `experiments/exp-020-R3/PROCEDURE.md`, `R5`, `R6`) and the exact `run_stage.py` invocation (`manifest.json` of every cell folder holds the `argv` and the commit).
