# Run summary: exp-NNN, <run id>

Copy this file to `research/results/exp-NNN/<run-id>/run-summary.md` when a run ends (also when
it failed) and fill it in. Keep it short. the <coordinator> reads it before accepting the result.

- **Goal:** what the run tests (plan and version).
- **Setup:** code commit, config, dataset and split (name, seed), pod (GPU type, datacenter,
- **Results:** the main numbers, with the file each comes from; what failed or surprised.

## Where each artifact lives

| Artifact | Location | Notes |
|---|---|---|
| Metrics, logs, plots | `research/results/exp-NNN/<run-id>/` and hf://buckets/<your HF user>/cuda-smarts | |
| Configs | | commit |
| Split script, seed, manifest | `experiments/splits/<name>/` | seed, commit |
| Raw data | not backed up: download script and SHA-256 manifest | source URL, version or date |
| Processed dataset or final splits | `<your HF user>/cuda-smarts-data` (private) | revision, or "not kept: why" |
| Best or final weights (safetensors) | `<your HF user>/cuda-smarts-models` (private) | revision, or "not kept: why" |
| Checkpoints left on the pod | `/workspace/...` | best and latest only |

## Checklist

Check each item, or write why it does not apply.

- [ ] Metrics, logs and plots are synced to the local repo. No raw data, datasets or weights
      were copied to the local machine.
- [ ] The split script, the seed and the split manifest are committed.
- [ ] Weights and new datasets worth keeping are pushed to the private Hugging Face repos, with
      a README (what it is, code commit hash, seed, date). Weights are in safetensors.
- [ ] At most two checkpoints remain for this run (best and latest); temporary shards, run
      caches and debug dumps are deleted.
- [ ] Raw data has its download script, source URL, version or date and SHA-256 checksums in
      the repo, and the checksums were verified after the download.
- [ ] No token or API key is in code, notebooks, configs or images.
- [ ] The pod is safe to stop: everything worth keeping is on the network volume or on Hugging
      Face. Pod: stopped / deleted / kept because ...
