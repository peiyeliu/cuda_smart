# exp-014 (a)-(c): reported nvMolKit defects, 0.7.0 vs main@b1158dd (unreleased 0.8.0)

Job `exp-014-20261129-072911-kxyz` (untimed; `experiments/exp-014/defects_job.sh`, code `af41a0736552`, 07:29-07:57 PT on 2026-11-29).
Post-hoc recheck; no verdict changes. Both environments: RDKit 2026.03.6, so one ground truth (the stored one; no
RDKit-version comparison needed). Each environment ran in a fresh process; each reproducer script in its own process.

**Outcome: every reported defect that was re-run is still present in main@b1158dd; none is fixed, none changed behaviour.**
All counts below are identical between the two versions, per pattern, and the 0.7.0 run reproduces the archived counts.

| defect (re-run input) | 0.7.0 | main@b1158dd | status |
|---|---|---|---|
| (a) full ChEMBL (2,854,800 molecules) x 1127 answered patterns, library DFS b2048 | 0 FP, 208 FN (patterns 1042: 128, 829: 80) | same | present |
| (a) same, raw DFS b4096 | 0 FP, 208 FN | same | present |
| (b) Ehrlich-Rarey (114,901 x 618 answered), raw DFS b4096 | 14,900 FP, 10,250 FN; 9 patterns | same | present |
| (b) same, library DFS b4096 | 14,900 FP, 12,313 FN; the 9 patterns + pattern 573 (2,063 FN, library only) | same | present |
| (b) `-!:` bond-negation FP (`er_repro_083/222/431/542/615.py`) | RDKit False, nvMolKit True | same output | present |
| (b) recursive ring-bond FN (`er_repro_255/273/312/543.py`) | RDKit True, nvMolKit False | same output | present |
| (c) A element conjunction (`repro_A_element_conjunction.py`) | disagrees | same output | present |
| (c) B `h` primitive (`repro_B_h_...py`, `repro_h_primitive.py`) | disagrees | same output | present |
| (c) C values > 255 (`repro_C_numeric_wraparound.py`) | disagrees | same output | present |
| (c) D `SubstructLibrary` prescreen (`repro_D_library_prescreen.py`) | library False, raw API and RDKit True | same output | present |
| (c) 44 minimal fuzz cases, original molecule + SMARTS | 44 disagree | 44 disagree | present |
| (c) same cases, re-parsed minimal pair | 27 disagree, 17 agree | same | present (the 17: not reproducible from the stored SMILES in either version) |

- Script outputs of the two versions differ only in the version header line.
- Rejected patterns are the same set in both: ChEMBL catalog 28 of 1155 (disconnected SMARTS, > 32 recursive SMARTS),
  Ehrlich-Rarey 1 of 619 (chirality). Behaviour changes #424 (maxMatches after uniquify) and #417 (reject queries
  > 64 atoms) change no outcome on these inputs.
- Not re-run (outside the plan): the exp-004 fuzz campaign at full scale (6.86e9 pairs), library GSI / raw GSI
  configurations (pattern 879, library GSI only, therefore unchecked on main), and ZINC.

Reproduce: `jobrunner job rerun exp-014-20261129-072911-kxyz`, or per environment from the repo root
`python experiments/exp-014/defects.py <out_dir>`; single reproducers: `python -I <script>` (paths in
`exp-014-20261129-072911-kxyz/<env>/c_fuzz.json`, which also holds their outputs). Raw numbers: `exp-014-20261129-072911-kxyz/{cuda_smart,cs_nvmain}/*.json`.
