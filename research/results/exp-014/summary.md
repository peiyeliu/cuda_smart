# exp-014: nvMolKit recheck on its development main (post-hoc; no verdict changes)

## Release status and build
0.8.0 is **not released** (checked 2026-11-29: PyPI, conda-forge, git tags, GitHub latest release; `release_status.md`).
Built **main@b1158dd (unreleased 0.8.0)** in env `cs_nvmain` with no source patch; its substructure tests pass
(143/143) (`build.md`; jobs `exp-014-20261129-030451-vpc1`, `...030731-cr24`). Same RDKit 2026.03.6 as the 0.7.0
environment. The main build was compiled by us for sm_120 only (Release); 0.7.0 is the conda-forge binary.

## (a)-(c) defects: job `exp-014-20261129-072911-kxyz` (code af41a0736552)
**All re-run defects are present in main@b1158dd, with counts identical to 0.7.0; none fixed.** ChEMBL x 1127
patterns: 208 FN (library and raw DFS). Ehrlich-Rarey: 14,900 FP + 10,250 FN (raw) / 12,313 FN (library); the same 9
patterns (plus library-only pattern 573). Fuzz groups A-D, the `-!:` and recursive ring-bond reproducers: same output.
Table and what was not re-run (GSI configurations, full fuzz campaign, ZINC): `defects.md`.

## (d) timing: job `exp-014-20261129-072927-6rde` (code 8d25c08add44)
ChEMBL seed-0 100k x the 1127 patterns nvMolKit answers (28 of 1155 rejected by both). Best setting by each version's
own sweep (16 settings, 1 warm-up + 1 timed): **library, DFS, batch 4096 for both**. Then 5 interleaved rounds
(order rotated), fresh process per arm, 1 warm-up + 1 timed repeat. Matching wall in seconds (n = 5):

| arm | median | mean ± std | range |
|---|---|---|---|
| nvMolKit 0.7.0 | 4.518 | 4.537 ± 0.070 | 4.454-4.614 |
| main@b1158dd | 4.523 | 4.493 ± 0.054 | 4.433-4.541 |
| our d2 (1e3 / 8 warps) | 0.486 | 0.487 ± 0.015 | 0.472-0.507 |

| per-round ratio | median | range |
|---|---|---|
| main / 0.7.0 | 0.984 | 0.980-1.020 |
| 0.7.0 / d2 | 9.25 | 8.78-9.77 |
| main / d2 | 9.12 | 8.95-9.60 |

- Outputs against RDKit (timed repeats): both nvMolKit versions 0 FP, 10 FN of 629,839 hits on this sample; d2 0 FP /
  0 FN (checked on its warm-up repeats).
- Walls exclude nvMolKit's library build (median 2.21 s for 0.7.0, 2.34 s for main) and, for d2, packed-data disk
  load and decode (about 0.22 s per repeat) as in the archived comparison.
- Machine: one job running at every 5-minute load sample; median SM clocks of the nvMolKit timed repeats 1.56-1.74 GHz,
  GPU max 71 °C, nvMolKit peak GPU memory about 19 GB. The driver reported throttle reasons 0x4 and 0x400 in
  the nvMolKit windows; d2's clocks were not sampled. d2 uses a 16-process CPU fallback pool.
- The archived same-day comparison (exp-003 T6) had nvMolKit 5.15 s, d2 0.62 s, ratio 8.3; both are faster today, so
  only within-session ratios should be compared.

## Rule outcome and sentences the <worker-W> may use
Rule: defects still present; no release, so **the headline stays 0.7.0** and the main build is shown next to it.
1. "As of 2026-11-29, 0.7.0 was the latest released nvMolKit; 0.8.0 was not released."
2. "The reported disagreements with RDKit that we re-ran are also present in a build of the development main branch
   (commit b1158dd, unreleased 0.8.0), with identical counts on full ChEMBL (208 false negatives) and the
   Ehrlich-Rarey set (14,900 false positives; 10,250 false negatives through the raw API, 12,313 through
   SubstructLibrary)."
3. "On the ChEMBL 100k sample the main build's matching time was within 2% of 0.7.0 (median per-round ratio 0.98,
   range 0.98-1.02; 4.52 s for both)."
Not supported: claims about the released 0.8.0, about full-ChEMBL or other-corpus speed of the main build, about the
cause of any defect, or about the library-GSI pattern 879 on main.

## Sessions
| job | what | outcome |
|---|---|---|
| `exp-014-20261129-030152-dujx`, `...030324-j8f8` | build attempts | failed (source not in snapshot; missing cuRAND headers) |
| `...030451-vpc1` | build | OK |
| `...030731-cr24` | tests + smoke | OK |
| `...031346-5owd` | first timed job | **incomplete, not used**: the WSL VM stopped about 24 s after start; cause not established |
| `...072911-kxyz` | defects | OK |
| `exp-014-20261129-072927-6rde` | timing | OK |

Deviation: per-arm time limits (900 s timing, 3600 s defects) were added after 5owd; none was hit. Raw numbers:
`metrics.json`, `exp-014-20261129-072927-6rde/{sweep_*.jsonl,rounds.jsonl,d2/runs.jsonl}`.
