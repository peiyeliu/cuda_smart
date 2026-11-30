# exp-009 v2: SIGMo baseline — **NO-GO at gate G3** (<worker-2>, 2026-11-29)

Full gate log with commands, versions, errors, licences and hours: `feasibility.md`. Numbers: `metrics.json`.

| gate | result |
|---|---|
| G1 oneAPI + NVIDIA plug-in under `$HOME` | PASS, with a substitution: Codeplay's binary plug-in is unobtainable; oneAPI DPC++ 2025.3.3 + CUDA adapter built from intel/llvm `v6.3.0` (<worker-P> clarification C1) |
| G2 SIGMo `b470d3c` builds and runs its sample | PASS, unpatched; `sm_80` PTX JIT on sm_120; job `exp-009-20261128-224636-4ric` |
| G3 correctness against RDKit ground truth | **FAIL**; job `exp-009-20261129-020946-6kxy` |
| G4 timing stability | not run |

| subset (rules fixed before any result) | queries | superset of RDKit | equal to RDKit | RDKit pairs missed |
|---|---|---|---|---|
| skeleton-expressible | 183 | 63 | 22 | 2,797 of 1,457,475 |
| pure element/bond graphs | 8 | 5 | 3 | 3 of 1,443 |

- Missed hits are deterministic but depend on which molecules share the batch (job `exp-009-20261129-021334-1c6l`).
  Cause not established; our non-documented toolchain is not excluded. No claim that SIGMo is wrong on its own stack.
- Extra hits are consistent with the matcher ignoring bond types (RDKit with all bonds `~` nearly reproduces SIGMo's
  PEB counts; that check was run outside the job runner).
- Side observations: total match count varies with the number of refinement steps (G2); the binary crashes at exit
  with `--skip-candidates-analysis` (job `exp-009-20261129-011816-0r4z`).
- **No SIGMo timing is a result of this experiment** (the G2 logs contain times from single, non-quiet runs).
- Paper (plan's no-go wording): what was tried and the gate it stopped at; SIGMo's published numbers with the hardware
  difference and no ratio.

Reproduce: `jobrunner job rerun <job id>`; requires the install in `$HOME/exp009` (steps in `feasibility.md`), which is
outside the repository.
