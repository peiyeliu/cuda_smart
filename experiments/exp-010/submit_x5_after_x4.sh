#!/bin/bash
# exp-010: the job runner does not keep submission order, so X5 is submitted only once X4 has left the queue (running or ended); it then starts after X4.
# Run in the background from the repo root. Refuses (exit 1) if code under experiments/ python/ csrc/ tests/ is uncommitted or the gated code changed.
set -e
X4=exp-010-20261127-122009-imsm; G=2491432; R=research/results/exp-010
while jobrunner jobs | grep -F "$X4 [queued]" >/dev/null; do sleep 60; done
jobrunner jobs
[ -z "$(git status --short -- experiments python csrc tests)" ] || { echo "NOT SUBMITTED: uncommitted code"; exit 1; }
[ -z "$(git diff --stat $G HEAD -- python csrc experiments/exp-010/adapters)" ] || { echo "NOT SUBMITTED: gated code changed"; exit 1; }
jobrunner job run --exp exp-010 --owner worker-2 --gpus 1 --cpus 22 --mem 24 -- env "X1_DIRS=$R/exp-010-20261126-230011-cfod $R/exp-010-20261127-122006-3r83" bash experiments/exp-010/run_session.sh X5
