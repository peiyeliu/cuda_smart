# exp-020 Pod 1 (RTX 4090) summary


## What ran (code commit per cell)
| Cell / step | Commit (bundle) | Where | Result |
|---|---|---|---|
| Gates, tuning, R1 chemblfull, R3 size_union1155 | rc2 e1496f11 | `R1/ R3/ tune/ ...` | exact; countfilter 7.18 / 7.16 s |
| D4 memory diagnosis (not a timing) | c1685810 | `rc3b/d4/` | memory kept by the allocator; malloc_trim returns 47 GiB with the arm alive |
| R3 size_n7605, single arm gpu_countfilter, 1+3 (deviation: five arms do not fit 116.4 GiB) | c1685810 (lazy truth) | `rc3b/R3_single/` | median 170.86 s (170.54-186.84), kernel 23.9 s, exact 935,896,879 pairs, max anon 94.0 GiB |
| Check P (selection cache) | rc3 ccab8808 | `rc3/P/` | all ok |
| Trim gate, calibration, drift (diagnostic bundle, NOT rc3) | af9bef93 | `trim/` | gate passed; trim median 174.00 s (+1.84%), kernel -0.37%; drift 169.88 s (-0.57%) |
| R6 rounds_chembl, gpu_trie alone (deviation: cpu_d2 from the A100) | rc3 ccab8808 | `rc3/R6run/` | 1+4 repeats, median 559.67 s (540.5-578.0), exact, max anon 73.5 GiB |

## Metrics
See `metrics.json` (walls of every run, medians of kernel_ms / loop_s / tail_s / decode_s).

## Surprising / known issues
- The 7,605 wall is host-loop bound (loop_s ~170, kernel ~24, decode ~145 s). Single reps vary: rep 1 of size_n7605 was 9% above reps 2-3.
- R6 ran 1+4 repeats, not the planned 1+5: `cell.sh` set `--time-limit-s 3000`, so run_stage exited 4 (stage limit) after repeat 4; repeat 5 could not end by 14:33Z when I noticed. Reported as a deviation.
- Trim half of the calibration is a diagnostic of a not-rc3 bundle; the result of record for size_n7605 is the c1685810 default-mode run.
- The `rc3/R3/` folder is an old diagnosis on the rc2 loading path (not a proof, not a timing).
- Tests on the pod: rc3 57 passed + 1 failed (known: needs a git checkout of the bundle), same failure on rc2, c1685810 and the diagnostic bundle.
- Not run here: R4 cold_w1a (planned; deviation, reason time: the exp-010 environment was not set up) and the optional twin block (reason time). split_n7605 is not planned on this pod.
