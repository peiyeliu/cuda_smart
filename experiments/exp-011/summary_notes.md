
## Bridge failure: cause analysis (plan "Timing protocol": written up before any new number is cited; ruled on in `research/plans/exp-011-review.md` §B)
4 of the 11 bridge comparisons are outside +-6%, all of them **faster** than in exp-010: W1a G_old -9.7%, W2 G_old -8.8%, W2 CE_old -9.6%, W1b-default
G_old -6.8%. The other 7 are between -3.1% and -4.7% (M0 arm B -4.0%), the anchors between -1.0% and -5.2%. Digests, RDKit pair counts, escape counts,
launch counts, task size (15,625) and process count (22) of the old arms are identical to exp-010, so the work done is the same.

Evidence (stage counters in `runs.jsonl`, medians, exp-010 job -> this plan):

| arm | parse | pack | extras | CPU engine | kernel | CPU-seconds | wall |
|---|---|---|---|---|---|---|---|
| W1a G_old (cfod -> 9dl2) | -3.0% | -10.3% | - | - | **-38.7%** (28.6 -> 17.6 s) | -9.9% | -9.7% |
| W2 G_old (3r83 -> h8ld) | -7.8% | -6.5% | -4.3% | - | **-22.2%** | -8.5% | -8.8% |
| W2 CE_old (3r83 -> h8ld) | -7.0% | -7.1% | -5.7% | -5.5% | - | -8.7% | -9.6% |
| W1b-default G_old (cfod -> 9dl2) | -5.6% | -9.2% | -3.9% | - | -7.5% | -8.8% | -6.8% |

- **CPU side:** every CPU stage is 3-10% faster, in arms with and without the GPU (set-up and import also shorter). Candidate causes: the new environment
  `cs_v5` (conda-forge Python / NumPy / RDKit instead of pip wheels) and the machine state on 11-29. **Not separated.**
- **GPU side:** same driver (621.14), kernel time 7-39% lower. `gpu_clocks.csv` shows memory clock 14,151 MHz as the most frequent busy state in 6ifx,
  9dl2 and h8ld, against 9,001 / 810 MHz in cfod / 3r83: the GPU ran in a higher power state than on 11-26/27. This was already so in M0 (before the
  reboot). Why (Windows power settings, power source) is not known.
- **Established:** the differences come with faster stage times on both processors for identical work. **Not established:** how much is environment and
  how much machine state. A control would be the exp-010 snapshot in `cs_exp010` (W2 G + CE-d2 and W1a G, 1 + 3, about 15 min on a quiet machine); not run.
- **Bearing on R:** R and S_new are ratios inside one session, on one machine state and one environment. A faster GPU favours G, so it does not explain
  R staying below 1.5. The absolute wall times of exp-011 should not be set against exp-010 wall times to quantify the packer's gain; use the old/new arms
  of the same session.
- M0's G_old / CE_old have no earlier value (clarification C1: this harness path was never timed on the 1155 union).
- X1b' started 20 s after X1a' ended: its first load-average line (23) is the decaying average of X1a'; no other job or `cs_v5` process was present
  (preflight, quiet start), and repeat 0 is a warm-up.

## Adapter paths on the native packer (gate G0, `gate.md`)
| adapter | path | Python Mol objects still built |
|---|---|---|
| W1a medchem | fast | none |
| W2 Klekota-Roth | fast (atom counts from the packed arrays) | none |
| NC, matching benchmark, PAINS-only | fast | none |
| W1b, W1b-default (rd_filters) | partly fast: parse and pack native, six RDKit descriptors in the Python pool | every molecule (second parse, inside the wall time) |

## Not done
- **X3 (break-even N sweep) was not repeated with the native packer** (dropped by the <coordinator> on 2026-11-29 to publish sooner). The break-even intervals of
  exp-010 (job exp-010-20261127-122008-iq66) are Python-packer values and keep that label.
- ZINC X5 and the M sweep X4 were not re-run (as planned); labels "Python packer, single run" / "Python packer" stay.
- No claim is made against a hypothetical C++ RDKit pipeline: our arms parse in C++ threads, the baselines in Python processes.

## Disclosure (clarification C2 item 7)
The first X1a' (job exp-011-20261129-083034-s4ua) was killed in the warm-up of W1b G_new with RAM and swap full: on the native path the Python extras of
one native task were one pool task (4 per 250k chunk), so each of the 22 workers ended up holding the molecules of a 62.5k task and at most 4 computed at
a time. The defect was found, and the split fixed (eb1a383: one subtask per worker, `ceil(len / procs)`; no other value tried), **after these warm-up
values on the timed corpus had been seen**: W1a P 2045 s, G_old 109.1, G_new 69.1, CE_old 144.1, CE_new 90.0; W1b L 584.6, P-ee 516.0, G_old 136.3. No R
for W1b existed then (G_new never finished), and the split was not selected by R or S. The task-size rule of job e2fl (22 threads x 4 tasks) was kept
without re-tuning; the W1b values of e2fl were measured with the defect and are not cited (`step0.md` addendum). M0, W1a and W2 do not use the changed
path. After the fix: partial re-gate (job k3oe: 78/78 digests, pytest 113 passed with both packers) and peak memory (job eiv8: peak process-tree RSS <= 8.5 GiB per arm; <= 8.6 GiB for the native arms in X1a').

## All exp-011 jobs
| job | what | outcome |
|---|---|---|
| exp-011-20261128-221205-be2n | Step 0 environment digests | passed |
| exp-011-20261128-224653-w50t | gate G0 | items 1-4, 6 and digests passed; 3 pytest failures (our bug, fixed c320914) |
| exp-011-20261129-011353-8bom | gate G0 pytest re-run | passed |
| exp-011-20261129-012323-e2fl | task-size rule | 22 x 4 (W1b rows measured with the later-found defect) |
| exp-011-20261129-021413-6ifx | **M0** | counts |
| exp-011-20261129-083034-s4ua | X1a', first attempt | **failed** (memory exhaustion, killed; warm-ups only; void) |
| exp-011-20261129-093650-k3oe | partial re-gate after eb1a383 | passed |
| exp-011-20261129-093725-6nyo | memory check | killed while queued, never ran (replaced) |
| exp-011-20261129-093839-eiv8 | memory check | passed |
| exp-011-20261129-101516-9dl2 | **X1a'** | counts (ruling §B of the review); quiet, 0 mismatches; bridge above |
| exp-011-20261129-172934-h8ld | **X1b'** | counts (ruling §B of the review); quiet, 0 mismatches; bridge above |

A reboot of the machine (WSL VM stop, cause unknown) happened at about 03:15 PST on 2026-11-29, after M0 had finished and before X1a'.
