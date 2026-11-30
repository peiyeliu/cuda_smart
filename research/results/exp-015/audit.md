# exp-015 Step 0: silent-fallback audit of `launch_match` (<worker-1>, 2026-11-29)
**Result: no run was found that used a silent fallback.** No finding to report. Pre-cleanup reference: commit `bd90271` (library code equal to eb1a383,
the gated code of the last timed jobs: `git diff eb1a383 bd90271 -- csrc python` is empty).

## Rules read from the code (`csrc/cuda/arm_a.cu`, `launch_match`, at bd90271; `g_mode`, `g_warps` are process globals)
- warps, modes 0 and 2-13: 4 and 16 honoured, **every other value runs as 8**.
- warps, remaining mode (last `else`: mode 1 and any unknown number, the pair kernel `match_kernel`): 1, 2, 8 honoured, **every other value runs as 4**.
- word width W, all modes except 13: 1 and 2 honoured, **every other value runs the W = 4 kernel** (mode 13 rejects unsupported W with an error).
- not silent: catalog limits of the count-filter / trie modes; shared-memory limit.

## What was checked
1. **Recorded requests** (`experiments/exp-015/audit_fallback.py`, every `*.json`, `*.jsonl`, `*.log` line with a `warps` field under
   `research/results/`, a superset of the cited jobs): only the values 4, 8, 16 occur. Rows with a recognised arm name: all accepted by their mode
   (the pair arm a1 only with 4 and 8). The rows without a recognised arm are summaries of such runs and guard / compile-check tables (values 4, 8, 16).
2. **Drivers that record nothing** (read at the current tree): exp-002 `tune.py` (mode 1 default, warps 1, 2, 4, 8: all honoured by the pair kernel),
   `tune_a0.py` (mode 1 with 8; mode 0 with 4, 8, 16), `arm_b.py`, `w4.py`; exp-003 `d2.py`, `arm_d.py`, `b2g.py`, `coo.py`, `nofp.py` (modes with 4, 8, 16;
   mode 1 with 8). The grid driver excludes a1 with 16. Library path (`api.py`): mode 6, 8 warps.
3. **Word width:** the packers produce W in {1, 2, 4} (molecules above 256 atoms go to RDKit). W = 8 and 16 are built only by the large-molecule path
   (`c1_gate.py`, `c2_pipeline.py`, `c2_patch.py`), which sets mode 13 before every such launch. No `_W8` / `_W16` packed file exists under `data/`.

Limit: for runs without a recorded value the check rests on the driver source as committed, not on a per-launch log.

## Mode numbers (clarification C1, added 2026-11-29)
The kernel mode numbers requested by cited runs and drivers are all known modes (0-13), so requested = used. Checked on the committed drivers: every
`cs_set_mode` argument under `experiments/` is a literal (0, 5, 11, 13), a loop over literal lists (values 0-11), or an entry of a driver's `MODE` table
(`a0`=0, `a1`=1, `b`=2, `c`=3, `d`=4, `d_nofilter`=5, `d2`=6, `d2_nofilter`=7, `b2`=8, `c2`=9, `a0p`=10, `b2g`=11, `b2nd`=11 or 12 depending on the
driver, `b2ndsl`=12, `d2big`=6, `b2big`=13; a name outside the table raises `KeyError` in Python, before any launch). The one computed form,
`0 if A.mode == "a0" else 1`, has argparse choices `a0` / `a1`. The recorded arm names in the scan below all belong to these tables (the rows marked as
not recognised are summaries and guard tables). The library path passes 6. **No cited run requested an unknown mode: no finding.**

## Scan output
```
?None,None,None                    warps  4 rows     8 files   3 arm not recognised
?None,None,None                    warps  8 rows    49 files  10 arm not recognised
?None,None,None                    warps 16 rows    12 files   2 arm not recognised
?None,None,b/c (v1 P[atom][nbw])   warps  4 rows     6 files   1 arm not recognised
?None,None,b/c (v1 P[atom][nbw])   warps  8 rows     6 files   1 arm not recognised
?None,None,b/c (v1 P[atom][nbw])   warps 16 rows     6 files   1 arm not recognised
?None,None,b/c (v1)                warps  4 rows     3 files   1 arm not recognised
?None,None,b/c (v1)                warps  8 rows     3 files   1 arm not recognised
?None,None,b/c (v1)                warps 16 rows     3 files   1 arm not recognised
?None,None,b2-global (scratch in global) warps  4 rows     6 files   1 arm not recognised
?None,None,b2-global (scratch in global) warps  8 rows     6 files   1 arm not recognised
?None,None,b2-global (scratch in global) warps 16 rows     6 files   1 arm not recognised
?None,None,b2/c2/d2                warps  4 rows     3 files   1 arm not recognised
?None,None,b2/c2/d2                warps  8 rows     3 files   1 arm not recognised
?None,None,b2/c2/d2                warps 16 rows     3 files   1 arm not recognised
?None,None,b2/c2/d2 (PT[bit][W])   warps  4 rows     6 files   1 arm not recognised
?None,None,b2/c2/d2 (PT[bit][W])   warps  8 rows     6 files   1 arm not recognised
?None,None,b2/c2/d2 (PT[bit][W])   warps 16 rows     6 files   1 arm not recognised
a0                                 warps  4 rows   686 files  34 ok
a0                                 warps  8 rows   206 files  12 ok
a0                                 warps 16 rows   166 files   9 ok
a0p                                warps  4 rows   154 files  10 ok
a0p                                warps  8 rows   576 files  57 ok
a0p                                warps 16 rows     8 files   2 ok
a1                                 warps  4 rows   108 files  11 ok
a1                                 warps  8 rows   174 files  15 ok
b                                  warps  4 rows    64 files   6 ok
b                                  warps  8 rows    64 files   6 ok
b                                  warps 16 rows    92 files   8 ok
b2                                 warps  4 rows    96 files   4 ok
b2                                 warps  8 rows   984 files  66 ok
b2                                 warps 16 rows    96 files   4 ok
b2g                                warps  4 rows    48 files   2 ok
b2g                                warps  8 rows    50 files   4 ok
b2g                                warps 16 rows    82 files   5 ok
b2nd                               warps  4 rows    48 files   2 ok
b2nd                               warps  8 rows    52 files   5 ok
b2nd                               warps 16 rows    82 files   5 ok
b2ndsl                             warps 16 rows    20 files   2 ok
c                                  warps  4 rows    64 files   6 ok
c                                  warps  8 rows    64 files   6 ok
c                                  warps 16 rows    92 files   8 ok
c2                                 warps  4 rows    96 files   4 ok
c2                                 warps  8 rows   499 files  52 ok
c2                                 warps 16 rows    96 files   4 ok
d                                  warps  4 rows    94 files   8 ok
d                                  warps  8 rows   122 files  10 ok
d                                  warps 16 rows    94 files   8 ok
d2                                 warps  4 rows    96 files   4 ok
d2                                 warps  8 rows  1274 files  96 ok
d2                                 warps 16 rows    96 files   4 ok
d2_nofilter                        warps  4 rows    48 files   2 ok
d2_nofilter                        warps  8 rows   262 files  32 ok
d2_nofilter                        warps 16 rows    48 files   2 ok
d2big                              warps  8 rows    12 files   1 ok
d_nofilter                         warps  4 rows    94 files   8 ok
d_nofilter                         warps  8 rows    94 files   8 ok
d_nofilter                         warps 16 rows   122 files  10 ok
```
