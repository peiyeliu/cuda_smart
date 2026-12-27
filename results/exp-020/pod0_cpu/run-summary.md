# Run summary: exp-020, Pod 0 (CPU), pod <pod>

  - This pod created 03:23:49Z. Time since 02:31:06Z at the end of the work (08:55Z): 6.4 h of 9.5 h.
- **Results** (files in this folder, `metrics.json` has the numbers):
  - Data (`data-prep.log`): ChEMBL 36 sha256 `f9c2fa73...` ok, 2,854,800 parsed, 15 failures equal `parse_failures.txt`, seed 0 equals the archived 100k list; E&R 114,901 molecules, 616 of 619 queries (rejected lines 378, 390, 436); catalogs n3000/n5000/n7605 match their checksums; ZINC20 10M and edge set 99,999 fetched and verified from the private dataset repo; `zinc_audit_1m` made (sha256 of the lines `b67e2641...`). The bundle has no `configs/data_manifest.json`, so `prepare_data.py` was run with `--manifest /workspace/data/manifest.json --update-manifest` (records the hashes it sees; the rc1 fuzz file hash was removed before the rc2 file was written; old manifest kept as `data-manifest-before-fuzz-rc2.json`).
  - 20,000-molecule projection (seed 42, 32 processes): ChEMBL x 7,605 48.0 s -> 1.90 h (actual about 1.75 h, 04:28 to 06:13Z); ZINC20 x 1,155 5.7 s -> 0.80 h (actual about 0.5 h with upload); E&R 3.9 s; fuzz with the 17 pathological patterns excluded 755 s -> 1.05 h (actual 1.2 h, 07:01 to 08:15Z). The fuzz sample of rc1 (100,000 patterns) was killed after about 45 min without a result (cause: the 17 patterns, <coordinator>'s review 96da81f6); that is why rc2 exists.
  - Ground truth (`truth-counts/*/counts.json`): ChEMBL 2,854,800 x 7,605 = 935,896,879 pairs (sha256 `508797b0...`); ZINC20 10,000,000 x 1,155 = 51,744,860 pairs (`66538b54...`); E&R 114,901 x 616 = 6,472,063; fuzz 99,999 x 99,983 = 437,566,642 pairs (`2fcafa5f...`); reproducers 48 x 48 = 600. 0 invalid molecules in every job.
  - `make_truth.py --cover --check-selection`: **exit 0**, 13 cells covered, each selection equals a direct RDKit run. `make_r6_catalogs.py --check` (on `catalog_K7605.smarts`) and `--zinc --check`: manifests match. (My first call passed the wrong list, `union.csv`, and printed "manifest DIFFERS": a wrong argument, not a mismatch; `post.log` shows both calls.) `split_info.py`: exit 0.
  - **Full-size check** (`fullsize.json`, exit 0): `peak_gb` **92.2**, `recommended_min_mem_gb` **124** (this is the `MIN_MEM_GB` for the GPU pods: they need at least 124 GB RAM). Times: loading the stored truth 155 s (R3 size_n7605 and R6 rounds_chembl each); R3: join 0.8 s, warm-up check 53.7 s, repeat check 10.4 s; R6: join 1.0 s, warm-up check 127.6 s, repeat check 15.2 s.
  - Tests `tests/cpu` with the one test `test_pack_writes_its_commit_refuses_dirty_trees_and_the_stage_manifest_carries_it` deselected by name (it needs a git checkout): 187 passed, 2 failed, 10 skipped. Both failures come from this pod, not from the code: (1) `test_cpu_engine_symbols` needs the program `nm` (no binutils in the slim image) and the built CPU libraries; the 10 skips are the native-library tests (conda RDKit has no development files). (2) `test_wall_time_is_the_librarys_own_and_joining_and_sorting_come_after_the_clock` measures 0.47 s because the first import of `rdkit_baselines` from the network volume takes 0.84 s; run from a copy on the local disk it passes (`1 passed`). Neither is covered here: the GPU pods build and run the native tests.
  - `preflight.sh` on this pod: `no GPU visible` and `RDKit headers not found` fail, as expected on a CPU pod with conda RDKit; the other checks passed (cores 32, memory, disk, token present).
- **Surprises:** the first host (see above); the fuzz set of rc1; **a token leak that I made and fixed:** my script that wrote `pod-environment.txt` ran with `set -x`, which printed the value of `$HF_TOKEN` in a `[ -n ... ]` trace line. It was in the pod's `/workspace/out`, in the bucket copy and in this folder for about 10 minutes. I replaced it by `<HF_TOKEN-REDACTED>` in all three places (the bucket file overwritten and read back clean; every file here and on the pod scanned for `hf_...` strings: none). Bucket and repo are private. the <coordinator> decides whether the human should rotate the token.

## Where each artifact lives

| Artifact | Location | Notes |
|---|---|---|
| Metrics, logs | `research/results/exp-020/pod0_cpu/` and hf://buckets/<hf-user>/cuda-smarts/research/results/exp-020/pod0_cpu | `metrics.json`, `fullsize.json`, `results.jsonl` (truth records), `split_info/` |
| Configs | in the bundles, commits 3c75d01c and e1496f11 | bundle 2 in the bucket `exp-020/bundle-e1496f11` |
| Split script, seed, manifest | `experiments/splits/zinc_audit_1m/`, `experiments/splits/r6_catalogs/`, `experiments/splits/fuzz_excluded/` | seed 42 |
| Raw data | not backed up: download scripts and SHA-256 in `prepare_data.py`, `configs/hf_files.json`; ChEMBL 36 (EBI FTP, sha256 f9c2fa73...), E&R (SIGMo repo b470d3c0), ZINC20 sample and edge set (private dataset repo) | |
| Processed dataset or final splits | `<hf-user>/cuda-smarts-data` (private, read back `private=True`): `truth/<job>/` (5 jobs), `truth/CHECKSUMS.txt`, `truth/README.md`, `truth/data-manifest.json`, `catalogs/` | the 10 large LFS files were compared with the local sha256: 10 of 10 match |
| Best or final weights | none | no model |
| Checkpoints left on the pod | none | the 20k projection samples and the temporary fuzz parts in the repo were deleted |

## Checklist

- [x] Metrics, logs and plots are synced to the local repo (no plots in this stage). No raw data, datasets or weights were copied to the local machine (228 KB).
- [x] The split script, the seed and the split manifest are committed (`experiments/splits/...`, in the commits above).
- [x] New datasets pushed to the private repo with a README (code commits, seed, date): `truth/README.md`. No weights.
- [x] No checkpoints; temporary shards (the 20k samples, the fuzz parts in the repo) deleted.
- [x] Raw data has its download script, source, version and SHA-256 checks in the repo; they passed after the download (`data-prep.log`).
- [x] No token or API key is in code, notebooks, configs or images; the one leak into a log is explained and removed above.
- [x] The pod is safe to stop: everything worth keeping is in the private dataset repo and the bucket (verified above). Pod: **deleted** at 09:30:45Z pod time after the closing check (no answer from the <coordinator> within the 30 minutes announced; `list-pods` shows it gone); the volume `<volume>` stays for Pod 1 and later (deleted by the <coordinator>'s decision, at most 14 days after 02:2xZ on 2026-12-21).
