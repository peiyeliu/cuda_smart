# exp-010 session notes (<worker-2>): actual run order and deviations
| order | session | job | night / window | note |
|---|---|---|---|---|
| 1 | X1a | exp-010-20261126-230011-cfod | Nov 26 23:00 | |
| 2 | X1b | exp-010-20261127-122006-3r83 | Nov 27 12:20 (author: start now, chain) | |
| 3 | X3 | exp-010-20261127-122008-iq66 | started ~14:48 | submitted after X1a-ee, started before it: the job runner does not keep submission order among queued jobs. X3 needs only X1a and X1b outputs (complete) |
| 4 | X2 | exp-010-20261127-122009-6niq | started ~19:00 | runner order |
| 5 | X1a-ee | exp-010-20261127-122007-bkcw | ~20:19-22:00 | |
| 6 | X4 | exp-010-20261127-122009-imsm | started ~22:00 | |
| 7 | X5 | exp-010-20261127-220248-g8rn | ~01:38-05:49 (Nov 28) | submitted 22:02 after X4 left the queue; author approved Nov 27 evening |

Deviations from the plan's order (X1a, X1b, X2, X3, X4, X5): nightly windows (<coordinator>) and runner order. Each session is one self-contained job; ratios are only taken within a session.
W2 memory check (untimed): exp-010-20261127-063619-qvfo. P-ee gate (untimed): exp-010-20261127-092635-5cip.

## Known issue: CPU-seconds (reported metric, no criterion)
In X3 (49 of 336 runs) and one X1b run the process-tree CPU-seconds exceed 24 busy cores, which is impossible: the sampler keyed processes by (pid, create_time), and create_time most likely drifts under WSL2, so a process was counted more than once. Wall times use a monotonic clock and are not affected. Treat CPU-s / cores of X1-X4 sessions as unreliable wherever they exceed 24 cores (they may be mildly high elsewhere too). Fixed (keyed by pid) for sessions submitted after Nov 27 19:00; X2, X4, X1a-ee were already queued with the old code.
