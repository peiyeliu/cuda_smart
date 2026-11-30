# exp-013: catalog-size series in one session, 2x2 {trie, filter} (post-hoc extension; no verdict changes)

Sessions: gate `exp-013-20261129-184732-7i5i` (60/60, `gate.md`), timed `exp-013-20261129-191001-puhl` (1 h 10 min, code 01f7eaabad31;
gate re-checked in repetition 0: 60/60). `exp-013-20261129-184557-le04` was cancelled just after start (reordering).
Every 5-minute load sample showed only this job running. Full ChEMBL 1 + 3 (7605: 1 + 5), 100k 1 + 5. Catalogs:
`step0.md`. Arm d2-nf = existing driver arm `d2_nofilter`; no kernel change.

## Outcome of the rule
d2 speed-up over a0' on full ChEMBL at K = 7605 (GPU scope 7,595), matching-stage wall:
**2.52x [2.49, 2.57]**, below 3: **rule not met**. The paper reports the trend and the exponents only; no
"exceeds 3x above N patterns" statement. Kernel-time ratio at 7605 is 3.39x (not the rule's metric).
The wall speed-up rises from 1.7-2.1x at 300-3000 patterns to 2.4-2.5x at 5000-7605, not monotonically (table).
Scaling exponent on full ChEMBL, wall: a0' 1.01, b2 1.04, c2 1.03, d2 0.91, d2-nf 0.84 (kernel: 1.00, 0.95, 0.94,
0.83, 0.80). Filter and trie (descriptive): the trie arms are slower than b2/c2 at 300-600 patterns, within 12% of b2 at
1155-3000, and faster than b2 at 5000 (24-27%) and 7605 (about 7%) on full ChEMBL; see the 2x2 table.

## Bridge to exp-007 B: **fails** (new/old wall 0.58-1.03; only one of 18 within 6%), cause identified in part
| evidence (exp-007 jobs js46 / qq0u / oxwu vs this job) | old | new |
|---|---|---|
| GPU power draw while busy, median (clock log) | 54-55 W | 150 W |
| SM clock while busy, median | 1290-1338 MHz | 2388 MHz |
| kernel time, same arm and size | | 1.6-1.9x shorter |
| budgets, warps, escaped pairs (full ChEMBL, d2 7605: 17,670) | identical | identical |
| RDKit fallback CPU-seconds | | within about 15% |
| kernel source csrc/cuda/arm_a.cu since exp-007's snapshot | unchanged | |

- The GPU ran under a much higher power limit today. The Nov-24 sessions were at about 55 W with the driver's
  software power-cap reason set (documented for exp-003 too). **Why the host's limit changed is not established.**
- Consequence for the ratios: kernels got 1.6-1.9x faster but CPU work did not. In several full-ChEMBL cells the wall
  is now limited by the RDKit fallback on 16 workers (d2 at 7605: about 619 CPU-s, about 39 s on 16 workers, vs a
  GPU loop of 36 s; tail 8.6 s, previously 0.6 s). This dilutes the arm ratios: a0'/d2 at 7605 was 3.42x (wall) in
  exp-007 and 2.52x now; the kernel ratio changed much less (about 3.6x to 3.39x).
- **Only this session's numbers should be cited**, as the plan says, together with the GPU power state. Numbers from
  sessions at the 55 W state must not be compared or mixed with numbers at today's state.

## Deviations and limits
- Per-run counters: sub-catalog passes and re-launch counts were not logged (driver reused unchanged).
- 3 timed repeats on full ChEMBL below 7605; some intervals are wide (3000: a0'/d2 1.89-2.17).
- One laptop, one session. nvMolKit not run at these sizes.


Gate re-check in repetition 0: 60 cells, 0 failed.

## full: median wall / kernel seconds (escaped pairs, RDKit tail s)

| K | a0' | b2 | c2 | d2 | d2-nf | n |
|---|---|---|---|---|---|---|
| 300 | 4.083 / 3.825 (173, 0.00) | 1.819 / 1.599 (163, 0.00) | 1.659 / 1.475 (163, 0.00) | 2.300 / 2.087 (8, 0.00) | 2.975 / 2.740 (8, 0.00) | 3 |
| 600 | 8.805 / 8.279 (42560, 0.09) | 3.494 / 3.229 (180, 0.00) | 3.329 / 3.049 (176, 0.01) | 4.224 / 3.851 (16, 0.00) | 5.100 / 4.802 (10, 0.00) | 3 |
| 1155 | 17.571 / 16.347 (70258, 0.42) | 10.627 / 6.118 (118426, 3.84) | 10.127 / 5.579 (33074, 3.79) | 10.099 / 7.252 (14596, 2.09) | 10.601 / 9.170 (14596, 0.75) | 3 |
| 3000 | 41.027 / 38.327 (71041, 0.32) | 19.524 / 13.998 (53999, 3.61) | 19.858 / 12.467 (19535, 5.44) | 19.669 / 14.864 (8852, 2.79) | 21.753 / 19.094 (8852, 0.70) | 3 |
| 5000 | 73.834 / 65.208 (582361, 0.83) | 41.951 / 22.528 (8609172, 10.81) | 33.079 / 21.165 (2030224, 7.33) | 30.594 / 23.089 (52670, 3.18) | 32.021 / 27.526 (52670, 0.65) | 3 |
| 7605 | 112.543 / 101.254 (584965, 0.69) | 47.986 / 36.222 (874415, 4.98) | 45.715 / 33.127 (210803, 6.30) | 44.706 / 29.905 (17670, 8.62) | 44.754 / 35.612 (17670, 2.27) | 5 |

## full: a0' / arm, wall [95%] (kernel)

| K | b2 | c2 | d2 | d2-nf |
|---|---|---|---|---|
| 300 | 2.24 [2.23, 2.30] (2.39) | 2.46 [2.41, 2.50] (2.59) | 1.78 [1.73, 1.80] (1.83) | 1.37 [1.35, 1.40] (1.40) |
| 600 | 2.52 [2.47, 2.55] (2.56) | 2.64 [2.61, 2.68] (2.72) | 2.08 [2.06, 2.15] (2.15) | 1.73 [1.71, 1.74] (1.72) |
| 1155 | 1.65 [1.65, 1.69] (2.67) | 1.74 [1.70, 1.78] (2.93) | 1.74 [1.74, 1.76] (2.25) | 1.66 [1.64, 1.67] (1.78) |
| 3000 | 2.10 [1.87, 2.13] (2.74) | 2.07 [1.85, 2.15] (3.07) | 2.09 [1.89, 2.17] (2.58) | 1.89 [1.83, 1.95] (2.01) |
| 5000 | 1.76 [1.74, 2.09] (2.89) | 2.23 [2.18, 2.29] (3.08) | 2.41 [2.39, 2.46] (2.82) | 2.31 [2.29, 2.33] (2.37) |
| 7605 | 2.35 [2.31, 2.48] (2.80) | 2.46 [2.30, 2.49] (3.06) | 2.52 [2.49, 2.57] (3.39) | 2.51 [2.44, 2.59] (2.84) |

## full: 2x2 {trie, filter}, time ratios, wall [95%] (below 1: the first is faster)

| K | d2-nf / b2 (trie, no filter) | c2 / b2 (filter, no trie) | d2 / c2 (trie, with filter) | d2 / d2-nf (filter, with trie) | interaction (d2/d2-nf)/(c2/b2) |
|---|---|---|---|---|---|
| 300 | 1.635 [1.617, 1.671] | 0.912 [0.907, 0.940] | 1.386 [1.361, 1.415] | 0.773 [0.766, 0.794] | 0.848 [0.823, 0.870] |
| 600 | 1.460 [1.431, 1.476] | 0.953 [0.931, 0.968] | 1.269 [1.225, 1.286] | 0.828 [0.804, 0.836] | 0.869 [0.837, 0.892] |
| 1155 | 0.998 [0.993, 1.030] | 0.953 [0.928, 0.992] | 0.997 [0.971, 1.022] | 0.953 [0.935, 0.955] | 1.000 [0.956, 1.026] |
| 3000 | 1.114 [0.981, 1.132] | 1.017 [0.890, 1.121] | 0.991 [0.875, 1.110] | 0.904 [0.866, 1.008] | 0.889 [0.786, 1.092] |
| 5000 | 0.763 [0.756, 0.902] | 0.789 [0.766, 0.947] | 0.925 [0.897, 0.949] | 0.955 [0.942, 0.962] | 1.212 [1.007, 1.247] |
| 7605 | 0.933 [0.897, 0.987] | 0.953 [0.931, 1.049] | 0.978 [0.902, 0.994] | 0.999 [0.966, 1.031] | 1.049 [0.938, 1.096] |

## full: scaling exponent beta [95%] (x = patterns in the checked GPU scope)

| arm | wall | kernel |
|---|---|---|
| a0' | 1.012 [1.009, 1.015] | 0.997 [0.992, 0.997] |
| b2 | 1.042 [1.014, 1.054] | 0.946 [0.942, 0.955] |
| c2 | 1.031 [1.024, 1.050] | 0.942 [0.936, 0.946] |
| d2 | 0.913 [0.906, 0.923] | 0.828 [0.825, 0.830] |
| d2-nf | 0.844 [0.837, 0.850] | 0.804 [0.801, 0.805] |

## 100k: median wall / kernel seconds (escaped pairs, RDKit tail s)

| K | a0' | b2 | c2 | d2 | d2-nf | n |
|---|---|---|---|---|---|---|
| 300 | 0.163 / 0.133 (6, 0.00) | 0.082 / 0.053 (6, 0.00) | 0.073 / 0.047 (6, 0.00) | 0.094 / 0.070 (0, 0.00) | 0.118 / 0.092 (0, 0.00) | 5 |
| 600 | 0.411 / 0.286 (1565, 0.09) | 0.134 / 0.107 (6, 0.00) | 0.126 / 0.100 (6, 0.00) | 0.155 / 0.128 (0, 0.00) | 0.193 / 0.163 (0, 0.00) | 5 |
| 1155 | 1.013 / 0.549 (2580, 0.41) | 0.846 / 0.204 (5101, 0.58) | 0.840 / 0.180 (1292, 0.59) | 0.778 / 0.241 (181, 0.49) | 0.842 / 0.307 (181, 0.49) | 5 |
| 3000 | 1.849 / 1.364 (2615, 0.40) | 1.085 / 0.451 (2276, 0.49) | 1.218 / 0.417 (749, 0.70) | 1.130 / 0.506 (181, 0.51) | 1.258 / 0.655 (181, 0.49) | 5 |
| 5000 | 3.402 / 2.325 (20488, 0.90) | 1.879 / 0.791 (317879, 0.79) | 1.580 / 0.720 (76442, 0.68) | 1.511 / 0.792 (3643, 0.50) | 1.577 / 0.967 (3643, 0.41) | 5 |
| 7605 | 4.529 / 3.629 (20579, 0.68) | 1.885 / 1.323 (33007, 0.26) | 2.137 / 1.218 (7851, 0.65) | 1.901 / 1.079 (487, 0.49) | 1.965 / 1.309 (487, 0.40) | 5 |

## 100k: a0' / arm, wall [95%] (kernel)

| K | b2 | c2 | d2 | d2-nf |
|---|---|---|---|---|
| 300 | 2.00 [1.89, 2.12] (2.52) | 2.23 [2.15, 2.30] (2.85) | 1.73 [1.66, 1.78] (1.92) | 1.38 [1.33, 1.42] (1.45) |
| 600 | 3.07 [3.01, 3.12] (2.69) | 3.26 [3.16, 3.32] (2.88) | 2.66 [2.52, 2.70] (2.23) | 2.13 [2.10, 2.20] (1.76) |
| 1155 | 1.20 [1.14, 1.40] (2.70) | 1.21 [1.15, 1.35] (3.05) | 1.30 [1.19, 1.40] (2.28) | 1.20 [1.14, 1.32] (1.79) |
| 3000 | 1.70 [1.66, 1.77] (3.02) | 1.52 [1.50, 1.59] (3.27) | 1.64 [1.51, 1.75] (2.70) | 1.47 [1.35, 1.51] (2.08) |
| 5000 | 1.81 [1.70, 1.86] (2.94) | 2.15 [1.91, 2.19] (3.23) | 2.25 [2.02, 2.39] (2.94) | 2.16 [2.04, 2.23] (2.40) |
| 7605 | 2.40 [2.33, 2.46] (2.74) | 2.12 [1.99, 2.18] (2.98) | 2.38 [2.09, 2.43] (3.36) | 2.30 [2.11, 2.35] (2.77) |

## 100k: 2x2 {trie, filter}, time ratios, wall [95%] (below 1: the first is faster)

| K | d2-nf / b2 (trie, no filter) | c2 / b2 (filter, no trie) | d2 / c2 (trie, with filter) | d2 / d2-nf (filter, with trie) | interaction (d2/d2-nf)/(c2/b2) |
|---|---|---|---|---|---|
| 300 | 1.450 [1.383, 1.535] | 0.897 [0.855, 0.950] | 1.289 [1.251, 1.335] | 0.798 [0.775, 0.823] | 0.889 [0.840, 0.941] |
| 600 | 1.442 [1.392, 1.461] | 0.940 [0.924, 0.971] | 1.228 [1.190, 1.297] | 0.801 [0.798, 0.859] | 0.852 [0.829, 0.913] |
| 1155 | 0.996 [0.908, 1.170] | 0.992 [0.894, 1.155] | 0.926 [0.865, 1.040] | 0.923 [0.858, 1.012] | 0.930 [0.780, 1.095] |
| 3000 | 1.159 [1.126, 1.263] | 1.122 [1.068, 1.157] | 0.928 [0.866, 1.025] | 0.898 [0.816, 0.972] | 0.801 [0.726, 0.883] |
| 5000 | 0.839 [0.790, 0.890] | 0.841 [0.792, 0.947] | 0.956 [0.849, 1.068] | 0.958 [0.886, 1.070] | 1.140 [1.000, 1.273] |
| 7605 | 1.043 [1.011, 1.137] | 1.134 [1.099, 1.216] | 0.890 [0.836, 1.014] | 0.967 [0.887, 1.103] | 0.853 [0.780, 0.990] |

## 100k: scaling exponent beta [95%] (x = patterns in the checked GPU scope)

| arm | wall | kernel |
|---|---|---|
| a0' | 1.004 [0.998, 1.012] | 1.009 [1.002, 1.016] |
| b2 | 1.025 [1.014, 1.041] | 0.971 [0.962, 0.979] |
| c2 | 1.066 [1.057, 1.088] | 0.978 [0.972, 0.986] |
| d2 | 0.954 [0.942, 0.986] | 0.849 [0.840, 0.873] |
| d2-nf | 0.892 [0.886, 0.911] | 0.827 [0.821, 0.841] |

## Decision rule

d2 speed-up over a0' on full ChEMBL at K = 7605: 2.52 [2.49, 2.57]. Rule (>= 3 and lower bound > 2.5): **not met**.

## Bridge to exp-007 B (median wall, this session / old)

| scope | K | arm | old job | old s | new s | new/old | within 6% |
|---|---|---|---|---|---|---|---|
| full | 1155 | a0' | js46 | 29.466 | 17.571 | 0.596 | NO |
| full | 1155 | b2 | js46 | 12.003 | 10.627 | 0.885 | NO |
| full | 1155 | d2 | js46 | 13.455 | 10.099 | 0.751 | NO |
| full | 3000 | a0' | 15m6 | 70.346 | 41.027 | 0.583 | NO |
| full | 3000 | b2 | 15m6 | 27.124 | 19.524 | 0.720 | NO |
| full | 3000 | d2 | 15m6 | 27.887 | 19.669 | 0.705 | NO |
| full | 7605 | a0' | qq0u | 192.198 | 112.543 | 0.586 | NO |
| full | 7605 | b2 | qq0u | 71.421 | 47.986 | 0.672 | NO |
| full | 7605 | d2 | qq0u | 56.150 | 44.706 | 0.796 | NO |
| 100k | 1155 | a0' | oxwu | 1.380 | 1.013 | 0.734 | NO |
| 100k | 1155 | b2 | oxwu | 0.825 | 0.846 | 1.026 | yes |
| 100k | 1155 | d2 | oxwu | 0.835 | 0.778 | 0.931 | NO |
| 100k | 3000 | a0' | oxwu | 2.836 | 1.849 | 0.652 | NO |
| 100k | 3000 | b2 | oxwu | 1.337 | 1.085 | 0.812 | NO |
| 100k | 3000 | d2 | oxwu | 1.341 | 1.130 | 0.843 | NO |
| 100k | 7605 | a0' | oxwu | 7.063 | 4.529 | 0.641 | NO |
| 100k | 7605 | b2 | oxwu | 2.779 | 1.885 | 0.678 | NO |
| 100k | 7605 | d2 | oxwu | 2.367 | 1.901 | 0.803 | NO |
