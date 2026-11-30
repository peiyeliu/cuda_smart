# exp-008: one data-centre GPU (NVIDIA H100), post-hoc "second machine" check: two runs

Run 1 (plan v2) and run 2 (plan v3, approved) are remote runs without job ids, cited by their notebook entries. Run 2 =
**session 2**. Post-hoc; no verdict, lead message or title changes.

## What stays and what is replaced (plan v3)
| result | status |
|---|---|
| sm_90 build, tests, guard, exactness gate, end-to-end output equality | passed in run 1; passed again in run 2; both listed |
| S4 GPU arms a0', b2, c2, d2 and a0' / d2 | **both sessions reported side by side**, neither replaces the other |
| S4 cpu-d2 and cpu-d2 / d2 | run 2 replaces run 1 (run 1: invalid configuration, not a result) |
| S5 wall times and R_cloud | run 2 replaces run 1 (run 1: invalid configuration, not a result) |

# Run 2 (session 2, 2026-11-30)

**Session 2 ran bundle `2eed368` plus hand-set environment variables** (deviations 1 and 2). Accepted by the <worker-P>
(`research/plans/exp-008-review.md`, "Addendum 2", commit 4341b85): the three deviations are accepted and recorded; S4 GPU
arms and S5 timings are citable with their labels; cpu-d2 / d2 = 3.47 is **descriptive only**, labelled "CPU-engine build
flag set by hand, not recorded".

Notebook: `research/notebook/cuda_smart-exp-008-20261130-212608.md` (complete run) and `...-212606.md` (failed attempt).
Data: `h100-run2/` (per-arm logs and timeline of S5 kept locally), `h100-run2/metrics_session2.json`,
`h100-run2-attempt1/`. Result tarball `data/exp008/cuda_smart_cloud_results_20261130T204025Z.tar.gz`, SHA-256
`50aaacbd6c1088ac48101dd727e575fa568f877bf636d9cbaa725e14702ca785` (computed locally; the author confirmed on 2026-11-30,
via the <coordinator>, that it matches the value the pod printed). Internal list `OUTPUT_SHA256SUMS`: **80 / 80 files ok** (attempt 1: 23 / 23). Bundle commit
`2eed3687250bc8c664074d4a47f9ad1f481c652d` (pre-cleanup library code + cloud scripts); the bundle's file list equals the
dry run's (`dryrun-v3.md`).

## Deviations (read first)
1. **Attempt 1 failed at S2b** (20:21 UTC, 525 s): 42 tests failed, 66 passed; "no kernel image is available" at
   `arm_a.cu:1127`. **Our script bug:** at commit 2eed368 `run_validation.sh` had lost the line exporting
   `CUDA_SMARTS_CUDA_ARCH`, `CUDA_SMARTS_NATIVE`, `XDG_CACHE_HOME`, `PYTHONWARNINGS` (cut by an edit when the CPU
   detection was added), so the JIT library was built for sm_120. The local dry runs could not show it (sm_120 laptop).
2. **Same-pod restart with environment variables set by hand** (reported by the <coordinator>):
   `CUDA_SMARTS_CUDA_ARCH=sm_90`, `CUDA_SMARTS_NATIVE=1`, `XDG_CACHE_HOME`, `PYTHONWARNINGS` (<worker-2>'s instruction
   also removed the environment and build directories first). No bundle file was changed. The result files do **not**
   record these variables: the architecture is confirmed by the passing tests; `CUDA_SMARTS_NATIVE=1` for the S3 / S4
   CPU engine cannot be verified from the outputs (the S5 harness sets it itself).
3. **Scope:** plan v3 allows a restart on the same pod after a failure in S0 / S1; this failure was in **S2**.
   <worker-P> ruling: accepted as a deviation outside the letter of Scope (a build fault of the S1 kind, no bundle file
   changed, the hand-set variables equal the lost export line). S5 and the GPU arms are unaffected by
   `CUDA_SMARTS_NATIVE` (it affects speed only).
4. Disk 50 GB (plan >= 60 GB); no disk error. `CUDA_VISIBLE_DEVICES` was also not exported (one GPU: no effect seen).
5. The pod page gives **28 vCPU**; the container's CPU quota (`cpu.max`) is **23**, so U = 23.

## CPU allocation and calibration
affinity 224, cgroup quota 23 (`/sys/fs/cgroup/cpu.max`), `--vcpus 28`, **U = 23** (source: cgroup quota). Calibration
passed: 22.99 cores with 23 processes (need >= 20.7), 23.94 with 46 (need <= 26.45). Fallback pool 16; S5 `--procs 23`,
`--threads 23`, 4 tasks per chunk.

## Steps (all exit 0; 2,604 s)
S0 7 s; S1 73 + 104 s; S2 patterns 3 s, tests 445 s (**108 passed, 3 skipped** (E&R not shipped), 4 deselected, each
packer), guard 1 s (**12 / 12** rejected, limit 232,448 B); S3 117 s (**0 failures**, 10 cells); calibration 28 s; S4
428 s (no checksum or count failure); S5 1,398 s (**16 runs, 0 failed, all digests equal** the M0 / W1a references).

## Matching stage (S4), wall seconds; one session, shared host; 100k and full 1 + 3 (6 % rule not triggered)
| corpus | arm | median | mean ± std | range | arm / d2 (per repeat) | kernel s | cores used | session 1: median, arm / d2 |
|---|---|---|---|---|---|---|---|---|
| 100k | a0' | 1.008 | 1.011 ± 0.005 | 1.007-1.017 | 0.92 (0.92-0.94) | 0.32 | 7.9 | 1.019, 0.93 |
| 100k | b2 | 1.166 | 1.170 ± 0.010 | 1.162-1.181 | 1.07 (1.06-1.08) | 0.13 | 6.4 | 1.177, 1.07 |
| 100k | c2 | 1.257 | 1.258 ± 0.003 | 1.255-1.261 | 1.15 (1.15-1.16) | 0.12 | 5.7 | 1.252, 1.14 |
| 100k | d2 | 1.092 | 1.090 ± 0.005 | 1.085-1.093 | 1.00 (1.00-1.00) | 0.17 | 6.0 | 1.099, 1.00 |
| 100k | cpu-d2 (descriptive only: CPU-engine build flag set by hand, not recorded) | 1.680 | 1.679 ± 0.006 | 1.672-1.684 | 1.54 (1.54-1.54) | - | 15.5 | invalid (not a result) |
| full | a0' | 12.232 | 12.229 ± 0.065 | 12.162-12.293 | 0.94 (0.93-0.94) | 9.05 | 16.5 | 12.174, 0.93 |
| full | b2 | 13.061 | 13.053 ± 0.034 | 13.016-13.082 | 1.00 (1.00-1.00) | 3.71 | 14.1 | 13.066, 1.00 |
| full | c2 | 12.531 | 12.602 ± 0.133 | 12.520-12.755 | 0.96 (0.96-0.98) | 3.26 | 13.9 | 12.665, 0.97 |
| full | d2 | 13.026 | 13.013 ± 0.047 | 12.961-13.052 | 1.00 (1.00-1.00) | 3.96 | 12.7 | 13.104, 1.00 |
| full | cpu-d2 (descriptive only: CPU-engine build flag set by hand, not recorded) | 45.241 | 45.171 ± 0.217 | 44.927-45.344 | 3.47 (3.47-3.48) | - | 15.6 | invalid (not a result) |

- **Rule: a0' / d2 on full ChEMBL, wall = 0.94** (session 1: 0.93), both below 1.5: "on H100 the advantage over the tuned
  per-pair kernel is smaller (0.94x)". The sm_120 verdict is unchanged.
- Kernel time a0' / d2: 2.28x full, 1.93x 100k (session 1: 2.28x, 1.95x). The wall of d2 is again set by the CPU
  fallback: GPU loop 5.1 s, tail 7.9 s (154 CPU-s on 16 workers); a0': loop 10.4 s, tail 1.9 s.
- **cpu-d2 / d2 = 3.47** on full ChEMBL, 1.54 on 100k (H100, Xeon Platinum 8480+, U = 23; cpu-d2 engine 24.9 s +
  single-thread decode 12.6 s of its 45.2 s). Not compared with the local value in words (plan). **Descriptive only: CPU-engine build flag set by hand, not recorded.**

## End to end (S5), native packer, cold from SMILES, full ChEMBL; wall seconds; 1 + 3 (6 % rule not triggered)
| workload | arm | median | mean ± std | range | cores used (median) | peak PSS GB |
|---|---|---|---|---|---|---|
| 1155 matrix | G_new | 45.6 | 45.7 ± 0.2 | 45.6-46.0 | 15.8 | 3.4 |
| 1155 matrix | CE_new | 59.3 | 59.1 ± 0.5 | 58.5-59.4 | 20.1 | 3.0 |
| W1a | G_new | 105.2 | 105.0 ± 0.4 | 104.5-105.3 | 12.3 | 5.0 |
| W1a | CE_new | 125.1 | 124.6 ± 1.7 | 122.8-126.0 | 20.0 | 4.7 |

| workload | R_cloud = CE_new / G_new (ratio of medians) | per repeat | wording band (exp-011 thresholds) |
|---|---|---|---|
| 1155 matrix | **1.30** | 1.29, 1.29, 1.30 | 1.1-1.5: "a small GPU gain, below 1.5" |
| W1a | **1.19** | 1.19, 1.21, 1.17 | 1.1-1.5: "a small GPU gain, below 1.5" |

- Always with: "on this instance (H100, U = 23 vCPUs usable, pod page 28), one session". R_cloud does not enter the 12.5
  rule and cannot change the lead message or the title.
- Descriptive: the GPU was idle 89-90 % of the G_new wall; the G_new arm used 15.8 / 12.3 cores (1155 / W1a) of 23,
  CE_new 20.1 / 20.0.

## GPU clocks / power and host load
| part | 1 s samples (busy >= 50 %) | SM clock busy median | power busy median / max | max temp busy | load1 median (range) | busy CPUs in /proc/stat, median (range) |
|---|---|---|---|---|---|---|
| S4 | 427 (87) | 1980 MHz | 338 / 375 W | 56 C | 23.3 (17.7-26.6) | 23.0 (17.1-31.6) |
| S5 | 1397 (61) | 1980 MHz | 193 / 281 W | 52 C | 24.4 (17.7-35.6) | 26.1 (8.6-37.7) |

Power limit 700 W. Whether `/proc/stat` inside the pod shows the whole host or only this container is not established, so
the last column bounds other tenants only loosely.

## Hardware (run 2)
H100 80GB HBM3 (compute 9.0, sm_90), driver 595.112.07, CUDA toolkit 12.9; Xeon Platinum 8480+ (224 logical CPUs
visible); pod page 28 vCPU (via the <coordinator>), quota 23; 2,015 GB RAM visible (allocation not told for this run); 50 GB disk.
Region and whether it is the same pod type / host as run 1: not stated.

## Session quality
Tight repeats (S4 std <= 0.217 s; S5 std <= 1.7 s); calibration passed; one session on a shared host; hand-set
environment variables (deviation 2).

After session 2 (repository only, not what ran): `run_validation.sh` has the export line again (identical to run 1's),
writes the effective environment into `manifest.txt`, and `cloud/test_env.sh` checks both statically in the dry run
(passes on the fixed script, fails on the 2eed368 one).

## Cost (project record only: no cost figure goes into anything meant for the paper)
*[cost details omitted in the public copy]*
*[cost details omitted in the public copy]* The rate and the
run-1 figure are estimates from the pod page and uptime.

---

# Run 1 (session 1), as reviewed (`research/plans/exp-008-review.md`)

Remote run, no job id; cited by notebook entry `research/notebook/cuda_smart-exp-008-20261130-164636.md`.
Preparation: dry run `exp-008-20261129-184909-2xe3` (`dryrun.md`). Data: `h100/` (unpacked result tarball; per-arm
logs and timelines kept locally, not committed), `h100/metrics.json`. Result tarball
`data/exp008/cuda_smart_cloud_results_20261130T063412Z.tar.gz`, SHA-256
`0fa336b59165e8fda04698dcfc69e7039f6c075a4d9319a4895d63ec02574845` (checked). The input checksums passed on the pod
(S0) and the `SHA256SUMS` returned equals the committed list; the result tarball has no per-output checksum list.

**Code that ran:** bundle commit `1b6064b056115787bfd8ebd77601a47ff600f663`, i.e. the code **before** the exp-015
cleanup. <worker-1> checked that the cleaned code's GPU PTX is identical (their check, not repeated here).

## Run 1: Read first: session limitation (our script's fault)
The script set CPU threads to "all vCPUs" with the count the operating system shows, **224** (the host: 2 x 56-core
Xeon Platinum 8480+, hyper-threads). In S5 every one of the 24 runs, both arms, used only **19.9-23.2 cores**
(CPU-seconds / wall), while the load average reached 119. The pod page shown by the author gives **28 vCPU** (reported 2026-11-30, via
the <coordinator>), so the script ran 224 threads on a 28-vCPU allocation: heavy oversubscription. The tarball itself does not
record the limit (no cgroup/affinity record). It affects S4 (cpu-d2 at 224 threads; RDKit fallback pool of 16) and both arms of S5 (224 threads and 224 worker
processes). Exactness results are not affected.

**Citability (<worker-P>, `research/plans/exp-008-review.md` section B, commit f9897d4):**
- Citable: S1 build; S2 tests and guard; S3 gate; S5 output equality (24 / 24); the S4 GPU arms a0', b2, c2, d2 **with the
  labels** "one session, shared host, no S4 clock log, CPU allocation unrecorded"; a0' / d2 = 0.93 is reported by the rule
  as a limitation, with the kernel ratio 2.3x beside it.
- Not citable as results: S4 cpu-d2 and cpu-d2 / d2, and all S5 wall times and R_cloud. Their rows stay below, marked.

## Run 1: Steps
| step | result | seconds |
|---|---|---|
| S0 checks | pass (input checksums ok) | 7 |
| S1 environments, CMake (sm_90), JIT, native packer, RDKit 2026.03.6 | pass | 71 + 104 |
| S2 pytest (gpu and slow included; nvMolKit baseline deselected), both packers | pass: 108 passed, 3 skipped (E&R data not shipped), 4 deselected, each | 447 |
| S2 shared-memory guard (limit 232,448 B) | pass: 12 of 12 configurations above the limit rejected (b/c v1 and b2/c2/d2, K+R = 14,625, W = 2 and 4, all warp counts; `h100/guard.json`) | 1 |
| S3 exactness gate | pass: **0 failures** in 10 cells (100k and full ChEMBL x 1155; a0', b2, c2, d2, cpu-d2; checksum against the archived RDKit ground truth) | 137 |
| S4 matching-stage session | complete: 100k 1 + 3, full 1 + 5 (6 % rule); all timed hit counts equal | 751 |
| S5 end-to-end session | complete: 1 + 5 (6 % rule), 24 runs, 0 failed, **all digests equal** the M0 / W1a references | 7554 |
| S6 package | complete; total 9,075 s (2.5 h, inside the 3 h limit) | |

## Run 1: Matching stage (S4), wall seconds
GPU arms: one session, shared host, no S4 clock log, CPU allocation unrecorded in the result files.

| corpus | arm | median | mean ± std | range | arm / d2 | kernel s (median) |
|---|---|---|---|---|---|---|
| 100k | a0' | 1.019 | 1.021 ± 0.005 | 1.017-1.026 | 0.93 | 0.32 |
| 100k | b2 | 1.177 | 1.171 ± 0.010 | 1.159-1.178 | 1.07 | 0.13 |
| 100k | c2 | 1.252 | 1.251 ± 0.004 | 1.246-1.254 | 1.14 | 0.12 |
| 100k | d2 | 1.099 | 1.097 ± 0.004 | 1.092-1.099 | 1.00 | 0.17 |
| 100k | cpu-d2 (**invalid configuration (CPU oversubscribed), not a result**) | 2.588 | 2.610 ± 0.041 | 2.585-2.657 | 2.35 | - |
| full | a0' | 12.174 | 12.206 ± 0.092 | 12.119-12.359 | 0.93 | 9.09 |
| full | b2 | 13.066 | 13.103 ± 0.118 | 13.013-13.308 | 1.00 | 3.74 |
| full | c2 | 12.665 | 12.666 ± 0.099 | 12.533-12.792 | 0.97 | 3.25 |
| full | d2 | 13.104 | 13.146 ± 0.178 | 12.955-13.440 | 1.00 | 3.99 |
| full | cpu-d2 (**invalid configuration (CPU oversubscribed), not a result**) | 67.172 | 65.628 ± 3.341 | 59.996-67.979 | 5.13 | - |

- **Rule: a0' / d2 on full ChEMBL = 0.93** (per repeat 0.91-0.94), below 1.5: "on H100 the advantage over the tuned
  per-pair kernel is smaller (0.93x)", to be added to the limitations. The sm_120 verdict is unchanged.
- Descriptive: kernel time a0' / d2 is 2.3x on full ChEMBL (1.95x on 100k), but the wall of the sharing arms is set by
  the CPU fallback here: for d2 the GPU loop is 5.2 s and the fallback tail after it 7.9 s (154 CPU-s on 16 workers);
  for a0' the GPU loop is 10.3 s and the tail 1.8 s.
- cpu-d2 / d2 = 5.13: **invalid configuration (CPU oversubscribed), not a result**.

## Run 1: End to end (S5), native packer, cold from SMILES, full ChEMBL; wall seconds, n = 5
All wall times and R_cloud in this section: **invalid configuration (CPU oversubscribed), not a result**. Only the output equality (24 / 24 digests) is citable.

| workload | arm | median | mean ± std | range | cores used (median) | peak PSS GB |
|---|---|---|---|---|---|---|
| 1155 matrix | G_new (invalid, not a result) | 162.9 | 165.2 ± 6.9 | 157.9-176.1 | 22.6 | 7.0 |
| 1155 matrix | CE_new (invalid, not a result) | 192.6 | 186.4 ± 19.3 | 152.6-199.9 | 23.2 | 6.6 |
| W1a | G_new (invalid, not a result) | 407.8 | 412.8 ± 32.7 | 374.4-462.5 | 20.8 | 14.9 |
| W1a | CE_new (invalid, not a result) | 496.7 | 482.6 ± 38.1 | 434.6-524.0 | 22.0 | 14.6 |

| workload | R_cloud = CE_new / G_new (ratio of medians) | per repeat |
|---|---|---|
| 1155 matrix (invalid, not a result) | 1.18 | 0.97, 1.15, 1.17, 1.14, 1.21 |
| W1a (invalid, not a result) | 1.22 | 1.13, 1.07, 1.35, 1.07, 1.24 |

- No threshold wording is applied to these ratios (<worker-P> ruling): **invalid configuration (CPU oversubscribed), not a result**.
- GPU idle share of the G_new wall (89-91 %): from the same invalid configuration, not a result.

## Run 1: Hardware
| item | value |
|---|---|
| provider / region | RunPod / "AP-IN-1" (the pod's location label as reported by the author; meaning not verified) |
| GPU | NVIDIA H100 80GB HBM3 (compute 9.0, sm_90; "H100 SXM" x1 on the pod page, consistent with the 700 W limit), 1 GPU, MIG disabled, ECC enabled |
| driver / toolkit | 595.112.07 / CUDA 12.9 (nvcc 12.9.86) |
| GPU power | limit 700 W (default 700, min 200). S5 clock log: SM up to 1980 MHz; power median 73 W, p95 145 W, max 198 W (mostly idle). **No clock log for S4.** |
| CPU | allocation **28 vCPU** (pod page); host 2 x Intel Xeon Platinum 8480+ (matches `lscpu`), 224 logical CPUs visible in the pod; no hypervisor line in `lscpu` |
| RAM | allocation 251 GB (pod page); 2,015 GB visible (host) in `free` |
| disk | 50 GB container disk, 42 GB free at start (plan asked at least 60 GB); no disk-space error in any log, so it did not affect the run; peak use not recorded |

*[cost details omitted in the public copy]*

## Run 1: Session quality and deviations
- CPU thread count and unrecorded CPU allocation (above): the main deviation.
- Shared host: load average was 17.7 at the first S5 sample; other tenants cannot be excluded. The session file's
  "quiet: true" only means no other job of our runner, which does not exist on the pod: it says nothing here.
- S4 records no GPU clocks or power (the plan's S6 lists them; only S5 has them).
- Disk 50 GB instead of >= 60 GB (no effect seen).
- *[cost details omitted in the public copy]* the script itself took
  2 h 31 min. How the rest was spent is not recorded. *[cost details omitted in the public copy]* it
  keeps growing while the pod exists (the cap would be reached at about 13.6 h of uptime).
- One session, one instance. Not run (plan): nvMolKit, RDKit pool and library baselines, E&R, ZINC, W1b, W2, warm mode.
- No re-run unless the <coordinator> says so (conditions: review section D). *[cost details omitted in the public copy]* A fix would take the thread count from the
  CPU allocation, record it, and add a clock log to S4; the bundle must then be rebuilt from the pre-cleanup commit
  (or the scripts ported). Not done; the <coordinator> and <worker-P> decide.
