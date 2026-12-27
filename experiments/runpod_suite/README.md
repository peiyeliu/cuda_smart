# RunPod suite

Stages R1-R8 of design section 6.1, written and dry-run locally; nothing here starts a pod or spends money. Every path, repository name and
environment is an option or an environment variable (`CS_DATA_DIR`, `CS_OUT_DIR`, `CS_RUN_DIR`, `CS_NVMOLKIT_<version>_PYTHON`, `HF_TOKEN`). On a pod:
code under `/workspace/code`, data under `/workspace/data`, outputs under `/workspace/out/<run-id>` (`CS_OUT_DIR`).

| File | Job |
|---|---|
| `preflight.sh` | cores (affinity and cgroup quota), CPU model, GPU/driver/CUDA, RDKit headers against the installed RDKit, nvMolKit environments, disk, memory, token present (never printed). Non-zero exit on failure |
| `prepare_data.py` | runs the scripts of `data/scripts/`, checks SHA-256 against `configs/data_manifest.json`, stops on a mismatch |
| `ground_truth.py` | RDKit only, imports nothing of this project; writes pairs, counts and SHA-256 |
| `tune.py` | one shared budget-and-warps rule per arm and GPU on the disjoint seed-1 100k sample; separate sweep per nvMolKit version -> `tuned.json` |
| `run_stage.py` | runs a stage by ID from `configs/stages.json` (arms, datasets, budgets, repeats); exactness, resume, time limit, throttling |
| `arms.py`, `nvmolkit_run.py` | the arms behind one interface; one environment and process per nvMolKit version |
| `monitor.py` | power, temperature, clocks, memory and throttle reasons at 1 Hz (10 Hz for 100k runs), plus CPU load |
| `detach.sh` | start / status / tail / stop of a background stage; every call returns within 25 s (pod command limit); the time limit is enforced |
| `transfer.py` | code bundle in, small results out, with SHA-256 manifests; target a local folder or `hf://` (token from the environment) |

## Order on a pod
1. `NVMOLKIT_PYTHONS="0.7.0=<python> 0.8.0=<python>" bash preflight.sh`
2. `python prepare_data.py --what chembl --dir $CS_DATA_DIR` (and `er`; ZINC20 follows the recipe in `data/scripts/README.md`)
3. `python tune.py --out $CS_OUT_DIR/tuned.json --gpu <A100|H100|RTX4090>`
4. `bash detach.sh start R1 36000 -- python run_stage.py --stage R1 --out $CS_OUT_DIR/R1 --gpu <GPU> --tuned $CS_OUT_DIR/tuned.json`; poll with `detach.sh status R1`
5. `python transfer.py push --src $CS_OUT_DIR --to hf://<bucket>/<prefix>` (only small files; no weights)

## Which stage serves which hypothesis
R1: H1, H2, H5 (baselines incl. nvMolKit 0.8.0 and 0.7.0, five arms, dedup ablation, fallback 2x2) | R2: generality, H6 | R3: H4 (pattern-count scaling, splitting ablation on the A100) |
R4: cold SMILES-to-output | the portability subset is no stage: `configs/pods.json` lists the cells and arms of each pod (`run_stage.py --pod`) | R6: warm mode with Q catalogs (H3) | R7: CPU strong scaling (C2) | R8: nvMolKit audit (C3, H6).

## Rules implemented in `run_stage.py`
Arms interleaved in rotated order, 1 warm-up + n repeats (7 at 100k; slow baselines 1 + 2). The full hit matrix is compared with the RDKit ground truth in the
warm-up and the SHA-256 of the pairs in every repeat; any difference stops the stage (exit 3, `failure.json`; nothing from that cell is valid). A repeat with a GPU
throttle reason is kept, flagged and re-run once. `manifest.json` has the commit, the config hash, CPU, GPU and core quota. Raw JSONL per repeat; `summary.json`/`.csv`
(median, 95% bootstrap interval, flagged count) can be rebuilt with `--summary-only`. A stage resumes without repeating finished cells and refuses to resume when the code or the config changed (exit 5);
`--time-limit-s` stops it with state `timeout` (exit 4). `--dry-run` runs every stage on the 1,000-molecule sample.
An arm that cannot run here (no nvMolKit environment, API option missing) is listed under `unavailable` in the summary, never dropped silently.

## Pod guide
Nothing in the suite creates a pod, a secret or any billable resource; the person running it does. The suite takes every path, name and limit as an option or environment variable.

**Variables:** `CS_DATA_DIR` (data), `CS_OUT_DIR` (outputs of the run), `CS_RUN_DIR` (state of detached stages), `HF_HOME=/workspace/hf` (model and dataset caches under the persistent workspace), `CS_COMMIT` (commit id, see below), `CS_NVMOLKIT_<version>_PYTHON` (one interpreter per nvMolKit version), `HF_TOKEN`.

**Code bundle and commit.** Run the frozen commit and nothing else.
1. From a checkout of the frozen commit: `python transfer.py pack --src <checkout> --out <bundle>`. It writes the file `COMMIT` (the commit being packed) into the bundle, and refuses a tree with uncommitted or untracked changes unless `--allow-dirty` (the file then says `<commit>-dirty`, which is not a valid run).
2. For a tree exported without `.git` (e.g. `git archive`), the hand step remains: `pack --src <dir> --out <bundle> --commit <commit>` (or put the id in `<dir>/COMMIT` first). `MANIFEST.json` lists the SHA-256 of every file, including `COMMIT`; no weights, pickles or files over `--max-mb`.
3. On the pod, `transfer.py pull` fetches and verifies it. The bundle has no `.git`, so the commit comes from `CS_COMMIT`, then the file `COMMIT`, then `git rev-parse HEAD` (retried). A real stage that finds no commit stops with exit 6 and writes no manifest. Set both `CS_COMMIT` and the file, and record the bundle's SHA-256 in `pod-environment.txt`.

**Secrets.** `HF_TOKEN` is passed to the pod only as a provider secret exposed as an environment variable. It is never written to a file, a command line, a log or an image; `preflight.sh` prints only that it is present.

**`pod-environment.txt`** (in `$CS_OUT_DIR`, before the first stage, no secrets): GPU type and count, driver and CUDA (`nvidia-smi`, `nvcc --version`), `python -V`, `pip freeze` and `conda list` of every environment, `/etc/os-release`, `lscpu`, core quota (affinity and cgroup), RAM, container image and tag, datacenter, the commit and the bundle's SHA-256. `preflight.sh` checks the cores, GPU, RDKit headers against the installed RDKit, the nvMolKit versions, disk, memory and the token; non-zero stops the pod.

**Spend.** `spend_log.py` is append-only (`$CS_OUT_DIR/spend.jsonl`): `pod-start --pod ID --gpu NAME --price USD_PER_H`, `stage-start/stage-end --stage S --pod ID`, `pod-stop --pod ID`, and `report --cap USD`. The cap of each pod is a parameter of `report`, set from whatever limit applies; `report` exits 1 above 90% of the cap and 2 at the cap, and the person running the pod stops the work then. Run `report` after every stage.

**Running a stage.** Every command on a pod has a short limit, so stages run detached:
`bash detach.sh start <name> <limit_s> -- python run_stage.py --stage <S> --out $CS_OUT_DIR/<S> --gpu <GPU> --tuned $CS_OUT_DIR/tuned.json`, then `detach.sh status <name>` and `detach.sh tail <name>` from sleeping polls. `detach.sh` writes `state`, `exit` and times to a status file (`running`, `finished <exit>`, `timeout`, `failed-to-start`) and enforces the time limit.

| Entry point | Does | Exit codes |
|---|---|---|
| `preflight.sh` | environment check | 0 ok, non-zero on a failed check |
| `prepare_data.py` | `--what chembl` (also writes the .smi files, rule for unparsable rows in `data/scripts/prepare_chembl.py`), `er` (writes `molecules.smi`, `queries.csv`: the 616 queries the compiler accepts), `catalogs` (CDK files at the pinned commit, builds the 3,000/5,000/7,605 lists), `fuzz`, `fetch` (private dataset repository, `configs/hf_files.json`), `edge-convert` (our pickle to arrays), `edge` | 1 on a checksum mismatch, 2 for a file with no checksum in the manifest |
| `ground_truth.py` | RDKit pairs and counts | non-zero on error |
| `tune.py` | per-arm configuration -> `tuned.json` | 3 when an arm has no exact configuration; a configuration the device refuses is recorded as `refused` |
| `run_stage.py` | one stage R1-R8; `--pod NAME` runs the cells and arms of `configs/pods.json` for that pod; `--truth-dir` is the stored ground truth | 0 done, 2 usage, 3 exactness failure (`failure.json`), 4 stage time limit, 5 code or config changed, 6 no commit, 7 no (or not covering) stored ground truth: a real run never computes it |
| `make_truth.py` | ground truth once on the CPU pod (jobs of `configs/truth_jobs.json`, resumable parts); `--cover` lists the cells of the stages that the stored truth does not cover; `--check-selection` compares each column/row selection with a direct run | 1 on a failed job, an uncovered cell or a differing selection |
| `h2_verdict.py` | H2 verdict from an R1 summary | 1 on missing input |
| `split_info.py` | catalog-split counts, no timing | 1 on failure |
| `fallback_check.sh` | slow-fallback measurement | the exit code of `fallback_speed.py` |
| `run_repro.py` | reproducer scripts under both nvMolKit versions | differences are recorded as results |
| `transfer.py` | bundle and result transfer with SHA-256 manifests | 1 on a changed or missing byte |

**A failed stage** leaves `status.json` (state `failed` or `timeout`), the raw JSONL of every finished repeat, and for exit 3 a `failure.json` naming the arm and the false positives and negatives; nothing from that cell is valid and the run stops until someone decides. **A resumed stage** is the same command: finished (cell, arm, repeat) rows are skipped, a superseded repeat is kept in the file but marked and not counted, and a changed code or config refuses to resume (exit 5). A killed process resumes the same way. Read the exit code of the stage itself, never the exit code of a wrapper around it.

**Bucket sync.** Small artifacts only, periodically during long stages and at the end:
`hf buckets sync $CS_OUT_DIR <bucket>/<prefix> --exclude "*.pt" --exclude "*.pth" --exclude "*.ckpt" --exclude "*.bin" --exclude "*.pkl" --exclude "*.pickle" --exclude "*.safetensors"` (leave out anything over 50 MB too; `transfer.py push --to hf://...` does the same and verifies). Pull it back with `transfer.py pull` and check the manifest.

**Check before teardown.** Delete a pod only when: every stage is `done` or its failure is explained; the bucket copy was pulled back and passes its SHA-256 manifest; results and logs are open locally; datasets and files worth keeping are in the private dataset repository, weights (if any) in the private model repository as safetensors; intermediate files are deleted; `spend_log.py pod-stop` was called. Then delete the pod and confirm with the provider's pod list that it is gone. A pod that will be idle for a long time is checked and deleted the same way, and a new one is started when work resumes.
