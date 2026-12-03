#!/bin/bash
# Submit a payload to the A30 queue and wait for the result.
# Usage: run_job.sh PAYLOAD.json NAME [RESULT_TIMEOUT_SECONDS]
# The file that SLURM_ENV names holds GIT_PAT and GIT_REPO. Never print it.
# SKILL_SCRIPTS is the folder of submit_job.sh, poll_submission.sh and poll_result.sh.
set -e
PAYLOAD=$1; NAME=$2; TMO=${3:-3600}
SLURM_ENV=${SLURM_ENV:-/home/claude/exp3/slurm.env}
SKILL_SCRIPTS=${SKILL_SCRIPTS:-/tmp/slurm_skill/scripts}
OUT=${OUT_DIR:-/tmp/solver_runs}
mkdir -p "$OUT"
set -a; source "$SLURM_ENV"; set +a
bash "$SKILL_SCRIPTS/submit_job.sh" "$PAYLOAD" "$NAME" 2>&1 | tail -1
bash "$SKILL_SCRIPTS/poll_submission.sh" "$NAME" 600 3 2>&1 | tail -1
bash "$SKILL_SCRIPTS/poll_result.sh" "$NAME" "$TMO" 3 > "$OUT/$NAME.raw" 2>&1 || true
python3 "$(dirname "$0")/parse_result.py" "$OUT/$NAME.raw" "$OUT/$NAME"
