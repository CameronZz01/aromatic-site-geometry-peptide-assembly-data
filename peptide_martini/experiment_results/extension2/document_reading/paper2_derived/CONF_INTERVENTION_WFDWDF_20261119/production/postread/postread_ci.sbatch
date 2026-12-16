#!/bin/bash
# Raw read of the 24 finished restrained runs on a compute node (the login node is not used for it; the dry-run too reads every
# production file in full). No resource defaults: submit with explicit partition, account, qos, GPUs/CPUs and wall time, under
# the author's authorisation for this pack.
# Arguments: ROOT READER_DIR LOCKS ATTEMPT WORKERS PER_RUN_TIMEOUT_SECONDS ANALYSIS_ENV_TGZ [--dry-run]
#SBATCH --job-name=p2ci-postread
#SBATCH --no-requeue
set -euo pipefail
[ "$#" -ge 7 ] || { echo 'Need ROOT READER_DIR LOCKS ATTEMPT WORKERS TIMEOUT ENV_TGZ [--dry-run]' >&2; exit 2; }
: "${SLURM_JOB_ID:?submit this script with sbatch}"
TASK_ROOT=$1; TASK_READER=$2; TASK_LOCKS=$3; TASK_ATTEMPT=$4; TASK_WORKERS=$5; TASK_TIMEOUT=$6; TASK_ENV=$7
shift 7
test "$(sha256sum "$TASK_ENV" | cut -d' ' -f1)" = 943bdd194cc2b5d55f1e2bfe228202fb489ed1359b50724865abe1d665e46c53
TASK_TMP=$(mktemp -d "${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/p2ci-postread-${SLURM_JOB_ID}-XXXXXX")
tar xzf "$TASK_ENV" -C "$TASK_TMP"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export XDG_CACHE_HOME="$TASK_TMP/cache" MPLCONFIGDIR="$TASK_TMP/mpl-cache"
TASK_PY="$TASK_TMP/analysis/bin/python"
exec "$TASK_PY" -I -B "$TASK_ROOT/postread/postread_ci.py" --root "$TASK_ROOT" --reader "$TASK_READER" --locks "$TASK_LOCKS" \
  --attempt "$TASK_ATTEMPT" --workers "$TASK_WORKERS" --timeout-seconds "$TASK_TIMEOUT" --python "$TASK_PY" "$@"
