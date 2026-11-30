# GPU power state per session (from existing logs; made 2026-11-29 ~21:00 PT)

Generator for the tables: `experiments/exp-013/gpu_power_states.py`. Times are local (PST). One GPU: RTX 5090 Laptop,
driver 621.14.

## What the logs show
- **Low state (GPU about 55 W under sustained load).** All logged sessions from 11-21 to 11-28 01:37: busy median
  51-56 W in the GPU-bound sessions (exp-003 T4b, exp-004 H1/Zg, exp-005 T2, exp-007 A/B except one 100k run, `...112903-azus`, at 75 W, exp-010 X1a/X3/X4), SM clock
  about 1.3-1.6 GHz. Short excursions to 80-180 W occur (see max and the p95 of some exp-007 100k sessions). The
  clearest example is exp-010 X4 (`...122009-imsm`, 11-27 22:02 to 11-28 01:37): p95 56 W, maximum 57 W.
- **High state (about 120-190 W under load).** First power log showing it: exp-011 M0 `...021413-6ifx`, **11-29 02:14**
  (busy median 121 W, p95 157 W, 2.28 GHz). Every later session with enough GPU load shows it: X1a' `9dl2`
  (125 / p95 177 W), exp-013 gate and timed (141-149 / p95 186-190 W, 2.37 GHz), exp-008 dry run; exp-014 nvMolKit
  windows 82-93 W median (up to 168 W), against 16-41 W medians in the nvMolKit windows of 11-20 to 11-24.
  X1b' `h8ld` (CPU-heavy workload) has a low busy median (53 W) but p95 102 and maximum 183 W.
- **When it changed:** between **11-28 01:37 and 11-29 02:14**. It was therefore already in the high state **before
  M0 and before the 11-29 07:26 reboot**, and it stayed high after that reboot.
  - The session 11-28 01:38-05:49 (exp-010 X5, `g8rn`; maximum 50 W) loads the GPU too lightly to say which state it was in.
  - A host reboot falls inside the window (previous boot's journal ends 11-28 13:14; boot at 14:32). This is a
    coincidence in time; the logs do not show that it caused the change.

## What cannot be determined from the logs
- The exact time of the change inside the window: no power log exists for the jobs run in it (exp-009 jobs, the exp-011
  gate and tune jobs). The job runner's per-minute GPU lines record temperature, not power.
- The power **limit** in any past session: no log records a limit field.
- Why it changed (Windows power mode, AC/battery, vendor performance profile, driver setting, something else).
- Whether the state was constant within the high period; there is no log between sessions.
- The clock-event reason `0x4` (software power cap) is recorded in both states, so it does not distinguish them.
  Several session logs do not record reasons at all.
- Medians over "busy" samples depend on the workload (CPU-bound sessions have few busy samples and low medians); use p95
  and the number of busy samples when reading a row.

## Current power fields (`nvidia-smi`, 2026-11-29 20:54:49, GPU idle, P0)
| field | value |
|---|---|
| power.limit | [N/A] |
| enforced.power.limit | 175.00 W |
| GPU current power limit (`-q -d POWER`, "Ceiling") | 175.00 W |
| default power limit | 95.00 W |
| min / max power limit | 5.00 / 175.00 W |
| power.draw (idle) | 25.39 W |
| SM clock / max | 690 / 3090 MHz |

Busy readings above the 175 W limit appear in several high-state logs (p95 up to 190 W, maxima above 200 W) and some
readings above 400 W were discarded as glitches; the power readings of this driver should be treated as approximate.

Host boots (`last -x reboot`): 11-21 11:05, 11-21 11:12, 11-23 07:57, 11-26 09:34, 11-26 12:27, 11-28 14:32, 11-29 07:26.

## Sessions with GPU logs
Includes some untimed jobs (gates, dry run, smoke). Sessions with fewer than 5 samples are omitted. Not in the tables
because no GPU log was found: exp-006, exp-009, exp-011 gate/tune, exp-004 CPU sessions (CPU only).

| first - last sample (local) | session (job id or directory) | command | busy / all samples | power busy median / p95 / max W | SM busy median MHz | max C | clock reasons while busy |
|---|---|---|---|---|---|---|---|
| 11/21 19:46 - 11/21 20:33 | exp-003/T4b |  | 1186 / 2714 | 55 / 58 / 143 | 1398 | 60 | 0x0004 98%, 0x0400 1% |
| 11/22 01:34 - 11/22 02:53 | exp-004/H1 |  | 1647 / 4667 | 55 / 56 / 119 | 1425 | 56 | 0x0004 99%, 0x0400 0% |
| 11/22 03:11 - 11/22 04:45 | exp-004/Zg |  | 1231 / 5371 | 55 / 55 / 135 | 1372 | 52 | 0x0004 96%, 0x0400 3% |
| 11/22 18:09 - 11/22 18:55 | exp-005/T2 |  | 1076 / 2667 | 55 / 74 / 143 | 1327 | 61 | 0x0004 98%, 0x0400 1% |
| 11/24 08:23 - 11/24 08:39 | exp-007-20261124-081946-3wew | run_A.sh | 411 / 894 | 55 / 59 / 127 | 1140 | 56 | 0x0004 98%, 0x0400 1% |
| 11/24 11:29 - 11/24 12:39 | exp-007-20261124-112903-azus | run_B100k.sh | 246 / 4180 | 75 / 126 / 183 | 1620 | 53 | 0x0004 90%, 0x0400 9% |
| 11/24 12:41 - 11/24 14:18 | exp-007-20261124-124133-psnj | run_B100k.sh | 332 / 5746 | 56 / 126 / 167 | 1548 | 54 | 0x0004 94%, 0x0400 5% |
| 11/24 14:20 - 11/24 14:29 | exp-007-20261124-142042-lxid | run_B.sh | 386 / 488 | 54 / 56 / 80 | 1331 | 56 | 0x0004 98%, 0x0400 1% |
| 11/24 14:29 - 11/24 14:35 | exp-007-20261124-142936-js46 | run_B.sh | 304 / 329 | 55 / 56 / 135 | 1305 | 58 | 0x0004 100% |
| 11/24 14:35 - 11/24 14:58 | exp-007-20261124-143524-5j3f | run_B.sh | 1284 / 1384 | 55 / 55 / 57 | 1320 | 56 | 0x0004 100% |
| 11/24 14:59 - 11/24 15:05 | exp-007-20261124-145930-oxwu | run_B.sh | 251 / 342 | 53 / 56 / 79 | 1297 | 59 | 0x0004 98%, 0x0400 1% |
| 11/24 15:06 - 11/24 15:20 | exp-007-20261124-150615-972y | run_er_coo.sh | 39 / 871 | 55 / 119 / 127 | 1650 | 52 | 0x0004 84%, 0x0400 15% |
| 11/24 15:21 - 11/24 15:35 | exp-007-20261124-152142-15m6 | run_B.sh | 703 / 811 | 55 / 56 / 101 | 1305 | 58 | 0x0004 100% |
| 11/24 15:35 - 11/24 16:11 | exp-007-20261124-153549-0p7m | run_B.sh | 1761 / 2121 | 55 / 56 / 111 | 1297 | 59 | 0x0004 99%, 0x0400 0% |
| 11/24 18:12 - 11/24 18:32 | exp-005-20261124-181241-h2c2 | run_er_session2.sh | 58 / 544 | 52 / 116 / 134 | 1968 | 50 | 0x0004 96%, 0x0400 3% |
| 11/24 18:12 - 11/24 18:32 | exp-005/ER_session2 |  | 58 / 544 | 52 / 116 / 134 | 1968 | 50 | 0x0004 96%, 0x0400 3% |
| 11/24 18:32 - 11/24 19:08 | exp-007-20261124-183246-qq0u | run_B.sh | 1778 / 2115 | 55 / 56 / 126 | 1290 | 57 | 0x0004 99%, 0x0400 0% |
| 11/26 16:42 - 11/26 17:33 | exp-010-20261126-163617-ejc7 | step0_tune.sh | 5 / 616 | 39 / 54 / 54 | 1642 | 50 | - |
| 11/26 23:00 - 11/27 06:35 | exp-010-20261126-230011-cfod | run_session.sh X1a ref_chembl.json | 40 / 5459 | 53 / 58 / 114 | 1402 | 54 | - |
| 11/27 06:36 - 11/27 06:49 | exp-010-20261127-063619-qvfo | python harness_session.py --sessio | 0 / 154 | - / - / 36 | - | 46 | - |
| 11/27 09:26 - 11/27 09:36 | exp-010-20261127-092635-5cip | run_gate_pee.sh | 0 / 114 | - / - / 20 | - | 44 | - |
| 11/27 12:20 - 11/27 14:47 | exp-010-20261127-122006-3r83 | run_session.sh X1b ref_chembl.json | 23 / 1765 | 32 / 54 / 83 | 1260 | 52 | - |
| 11/27 14:47 - 11/27 19:00 | exp-010-20261127-122008-iq66 | run_session.sh X3 | 34 / 3035 | 52 / 57 / 111 | 1582 | 53 | - |
| 11/27 19:00 - 11/27 20:19 | exp-010-20261127-122009-6niq | run_session.sh X2 ref_chembl.json | 34 / 944 | 20 / 57 / 109 | 611 | 52 | - |
| 11/27 20:19 - 11/27 22:01 | exp-010-20261127-122007-bkcw | run_session.sh X1a-ee ref_chembl.j | 7 / 1222 | 41 / 53 / 54 | 1530 | 51 | - |
| 11/27 22:02 - 11/28 01:37 | exp-010-20261127-122009-imsm | run_session.sh X4 | 22 / 2580 | 51 / 56 / 57 | 1511 | 51 | - |
| 11/28 01:38 - 11/28 05:49 | exp-010-20261127-220248-g8rn | run_session.sh X5 | 12 / 3008 | 28 / 38 / 50 | 1098 | 52 | - |
| 11/29 02:14 - 11/29 03:01 | exp-011-20261129-021413-6ifx | run_session.sh M0 exp-011-20261128 | 28 / 565 | 121 / 157 / 176 | 2284 | 67 | - |
| 11/29 08:30 - 11/29 09:35 | exp-011-20261129-083034-s4ua | run_session.sh X1a exp-011-2026112 | 10 / 684 | 128 / 157 / 324 | 2261 | 68 | - |
| 11/29 09:36 - 11/29 09:42 | exp-012-20261129-093555-0asv | profile_job.sh smoke | 12 / 515 | 49 / 189 / 195 | 1020 | 63 | 0x0400 75%, 0x0004 25% |
| 11/29 09:42 - 11/29 09:56 | exp-011-20261129-093839-eiv8 | run_memcheck.sh | 7 / 148 | 117 / 135 / 393 | 652 | 68 | - |
| 11/29 10:15 - 11/29 17:29 | exp-011-20261129-101516-9dl2 | run_session.sh X1a exp-011-2026112 | 61 / 4568 | 125 / 177 / 215 | 2197 | 69 | - |
| 11/29 17:29 - 11/29 18:45 | exp-011-20261129-172934-h8ld | run_session.sh X1b exp-011-2026112 | 15 / 799 | 53 / 102 / 183 | 862 | 61 | - |
| 11/29 18:48 - 11/29 19:09 | exp-013-20261129-184732-7i5i | run.sh gate | 126 / 250 | 141 / 186 / 246 | 2381 | 83 | 0x0004 84%, 0x0400 15% |
| 11/29 19:25 - 11/29 19:41 | exp-008-20261129-184909-2xe3 | dryrun.sh 1b6064b056115787bfd8ebd7 | 18 / 186 | 127 / 154 / 185 | 2085 | 70 | - |
| 11/29 19:42 - 11/29 20:52 | exp-013-20261129-191001-puhl | run.sh timed | 613 / 848 | 149 / 190 / 243 | 2370 | 84 | 0x0004 88%, 0x0400 11% |

Discarded readings above 400 W: {'exp-012-20261129-093555-0asv': 80, 'exp-007-20261124-142042-lxid': 1, 'exp-007-20261124-152142-15m6': 1, 'exp-007-20261124-150615-972y': 1, 'exp-007-20261124-153549-0p7m': 1, 'exp-007-20261124-112903-azus': 4, 'exp-007-20261124-183246-qq0u': 3, 'exp-007-20261124-081946-3wew': 7, 'exp-007-20261124-145930-oxwu': 2, 'exp-007-20261124-143524-5j3f': 2, 'exp-007-20261124-124133-psnj': 8, 'exp-007-20261124-142936-js46': 3, 'exp-011-20261129-093839-eiv8': 1, 'exp-011-20261129-083034-s4ua': 2, 'exp-011-20261129-101516-9dl2': 1, 'exp-005-20261124-181241-h2c2': 317, 'exp-005/ER_session2': 317}

| first run (local) | nvMolKit runs in | n | power in the matching window, median (range) W | SM median MHz | max C |
|---|---|---|---|---|---|
| 11-20 19:35 | exp-001 | 291 | 39 (16-55) | 1605 | 62 |
| 11-21 18:37 | exp-003/T6_nv | 10 | 27 (16-41) | 699 | 55 |
| 11-22 02:16 | exp-004/H1/nv | 8 | 41 (17-43) | 1387 | 56 |
| 11-22 03:48 | exp-004/Zg/nv_pains | 3 | 16 (13-16) | 180 | 51 |
| 11-22 04:16 | exp-004/Zg/nv_1127 | 2 | 16 (16-16) | 180 | 51 |
| 11-22 18:53 | exp-005/T2/nv_er | 10 | 41 (40-50) | 1586 | 50 |
| 11-24 18:17 | exp-005/exp-005-20261124-181241-h2c2/nv_er | 20 | 41 (38-88) | 1594 | 52 |
| 11-29 03:08 | exp-014/exp-014-20261129-030731-cr24 | 2 | 82 (81-82) | 1560 | 65 |
| 11-29 07:57 | exp-014/exp-014-20261129-072927-6rde | 42 | 93 (19-168) | 1830 | 78 |
