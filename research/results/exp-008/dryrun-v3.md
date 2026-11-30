# exp-008 v3 local dry run (preparation; no cloud result)

Job `exp-008-20261130-110148-x4mq` (1 h 04 min, laptop RTX 5090), bundle commit `2eed3687250bc8c664074d4a47f9ad1f481c652d` (branch
`exp-008-v3` = `bd90271` library code + cloud scripts only). All checks passed (`exp-008-20261130-110148-x4mq/runs.txt`):
- Run A, `taskset -c 0-7`, `--vcpus 22`: U = 8 (affinity); calibration passed (7.84 cores with 8 processes, 7.79 with
  16); S0-S5 complete in 2,778 s (S1 89 s, S2 240 s, S3 139 s, calibration 28 s, S4 530 s, S5 1,747 s); 108 tests per
  packer; guard 20 / 20; gate and S4 without failure; S5 16 runs, digests equal; output checksums ok.
- Run B, wrong `--vcpus 4`, no affinity limit: calibration failed as intended (7.9 cores with 8 processes > 4.6);
  cpu-d2 and S5 skipped; exactness and GPU arms ran; its exit code 1 is the expected "not complete".
- `cpus.sh` tests (made-up cgroup v2 / v1 trees, affinity, missing --vcpus): all ok (`exp-008-20261130-110148-x4mq/test_cpus.log`). A real
  cgroup CPU quota could **not** be exercised locally (no permission to create one).
- Timings here are not results.
- Bundle to ship: `data/exp008/cuda_smart_cloud_2eed368725.tar.gz`, 897,607,324 bytes, SHA-256
  `af8d64d730f7eebdf6111d987857658e547c9df2c35012fd3321c7084756d630`; per-file list
  `experiments/exp-008/cloud/SHA256SUMS`. README inside the bundle has generic names and estimates; the repository
  README has the exact ones.
- Earlier attempts: `...165528`/`...165539` entries (mis-submitted, nothing ran), `...085601-d0rb` (stopped by the <coordinator>
  on the author's request).

## Added 2026-11-30 (<worker-P>'s request): cgroup quota reader on fixture files
`experiments/exp-008/cloud/test_cpus.sh` (repository version; the reader `cpus.sh` is **byte-identical** to the one in
the bundle, so no new bundle commit and no new dry run). The reader takes its paths as parameters (`CGROUP_ROOT`,
`PROC_CGROUP`, `PROC_STATUS`). All cases ok on 2026-11-30: v2 `cpu.max` "2800000 100000" -> 28; "max 100000" -> no
limit; v1 `cfs_quota_us` -1 -> no limit; v1 2800000 / 100000 -> 28; missing files -> no limit; plus the earlier cases
(parent groups, fractional quota, affinity lists, missing `--vcpus`).
**A real cgroup quota was not exercised** (fixture files only). The safeguards on the pod are the required
`--vcpus N` (U can never exceed it) and the calibration, which skips the timed CPU parts if U is wrong.
