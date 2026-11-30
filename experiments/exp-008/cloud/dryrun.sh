#!/usr/bin/env bash
# exp-008 v3 local dry run, as a job from the repo root. The bundle and these scripts come from <commit>:
#   jobrunner job run --exp exp-008 --owner <worker-2> --gpus 1 --cpus 22 --mem 24 -- bash -c 'git show "$0:experiments/exp-008/cloud/dryrun.sh" > "$JOB_OUT/dryrun.sh" && bash "$JOB_OUT/dryrun.sh" "$0"' <commit>
# Run A: whole script under `taskset -c 0-7` with --vcpus 22: must find U = 8, pass calibration and finish complete.
# Run B: whole script with a wrong --vcpus 4 (no taskset): calibration must fail and cpu-d2 / S5 must be skipped.
set -euo pipefail
commit=${1:?commit}; out=${JOB_OUT:?}
tmp=$(mktemp -d "${TMPDIR:-/tmp}/exp008run.XXXXXX"); trap 'rm -rf "$tmp"' EXIT
git show "$commit:experiments/exp-008/cloud/build_bundle.py" > "$tmp/build_bundle.py"
python3 "$tmp/build_bundle.py" --commit "$commit" --out data/exp008 --list "$out/SHA256SUMS.txt" | tee "$out/bundle.json"
bundle=data/exp008/cuda_smart_cloud_${commit:0:10}.tar.gz; rc=0
note() { echo "$*" | tee -a "$out/runs.txt"; }
# static check of the environment exports, before any run
git show "$commit:experiments/exp-008/cloud/run_validation.sh" > "$tmp/run_validation.sh"; git show "$commit:experiments/exp-008/cloud/test_env.sh" > "$tmp/test_env.sh"
bash "$tmp/test_env.sh" "$tmp/run_validation.sh" | tee "$out/test_env.log" || { note "CHECK FAILED: environment exports (static)"; exit 1; }
run() {   # run <name> <affinity list or -> <vcpus>
  local name=$1 cores=$2 n=$3 B r=0 pre=()
  mkdir -p "$tmp/$name"; tar -xzf "$bundle" -C "$tmp/$name"; B=$(ls -d "$tmp/$name"/cuda_smart_cloud_*)
  if [ "$name" = A ]; then bash "$B/experiments/exp-008/cloud/test_cpus.sh" 2>&1 | tee "$out/test_cpus.log" || { note "CHECK FAILED: test_cpus.sh"; rc=1; }; fi
  [ "$cores" = - ] || pre=(taskset -c "$cores")
  env -u PYTHONPATH PATH=/usr/local/bin:/usr/bin:/bin:/usr/lib/wsl/lib NVCC="${NVCC:-/usr/local/cuda-12.9/bin/nvcc}" "${pre[@]}" bash "$B/run_validation.sh" --vcpus "$n" || r=$?
  note "run $name (cores $cores, --vcpus $n): exit $r"
  mkdir -p "$out/$name/results"; cp "$B"/cuda_smart_cloud_results_*.tar.gz* "$out/$name/"; cp -r "$B"/results/*/. "$out/$name/results/"
  if ( cd "$out/$name/results" && sha256sum -c --quiet OUTPUT_SHA256SUMS ); then note "run $name: output checksums ok"; else note "CHECK FAILED: run $name output checksums"; rc=1; fi
  rm -rf "$tmp/$name"
}
check() { if grep -qE "$2" "$1"; then note "check ok: $3"; else note "CHECK FAILED: $3"; rc=1; fi; }
run A 0-7 22
check "$out/A/results/manifest.txt" '^cpus=8$' "A: U = 8 under taskset"
check "$out/A/results/manifest.txt" '^calibration=passed$' "A: calibration passed"
check "$out/A/results/manifest.txt" '^final=complete$' "A: complete"
check "$out/A/results/manifest.txt" '^env_CUDA_SMARTS_CUDA_ARCH=sm_[0-9]+$' "A: GPU architecture exported"
check "$out/A/results/manifest.txt" '^env_CUDA_SMARTS_NATIVE=1$' "A: native CPU build exported"
check "$out/A/results/manifest.txt" '^env_XDG_CACHE_HOME=.+/cache$' "A: build cache inside the bundle"
check "$out/A/results/manifest.txt" '^env_PYTHONWARNINGS=ignore$' "A: warnings setting exported"
run B - 4
check "$out/B/results/manifest.txt" '^cpus=4$' "B: U = 4"
check "$out/B/results/manifest.txt" '^calibration=FAILED' "B: calibration stops a wrong --vcpus"
check "$out/B/results/steps.tsv" 'S5_end_to_end.skipped' "B: S5 skipped"
check "$out/B/results/manifest.txt" '^final=exactness and GPU matching complete' "B: final state"
exit $rc
