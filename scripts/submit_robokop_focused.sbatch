#!/usr/bin/env bash
# Submit with:
#   sbatch scripts/submit_robokop_focused.sbatch
#
# This job is CPU-only. The extractor is limited mainly by the remote ROBOKOP
# service and disk/network I/O, not by CPU count or GPU hardware.

#SBATCH --job-name=robokop-focused
#SBATCH --partition=hov,general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --requeue
#SBATCH --output=slurm-robokop-focused-%j.out
#SBATCH --error=slurm-robokop-focused-%j.err

set -Eeuo pipefail

# Slurm executes a spool copy of this script, so BASH_SOURCE is not the
# repository path. Submit from the repository root (or set ROBO_PROJECT_DIR).
PROJECT_DIR="${ROBO_PROJECT_DIR:-${SLURM_SUBMIT_DIR:-}}"
if [[ -z "${PROJECT_DIR}" || ! -f "${PROJECT_DIR}/robokop_extract_protein_drug_disease.py" ]]; then
  printf '%s\n' "ERROR: Submit from the repository root, or set ROBO_PROJECT_DIR to that directory." >&2
  exit 2
fi
ENV_PREFIX="${ROBO_CONDA_ENV:-/nas/longleaf/home/cleber/conda-envs/robokop-proteome}"
ROBO_RUN_DIR="${ROBO_RUN_DIR:-/users/c/l/cleber/robokop_focused_protein_pairs/focused_pairs}"

# Store data and the restartable SQLite state separately from source code.
# ROBO_RUN_DIR remains overridable for a different Longleaf project location.
mkdir -p "${ROBO_RUN_DIR}" "${ROBO_RUN_DIR}/tmp"
cd "${PROJECT_DIR}"

if ! command -v conda >/dev/null 2>&1; then
  module purge
  module load miniforge 2>/dev/null || module load anaconda 2>/dev/null
fi
CONDA_BASE="$(conda info --base)"
source "${CONDA_BASE}/etc/profile.d/conda.sh"
conda activate "${ENV_PREFIX}"

export PYTHONUNBUFFERED=1
export PYTHONHASHSEED=0
export TMPDIR="${ROBO_RUN_DIR}/tmp"
export SQLITE_TMPDIR="${TMPDIR}"

printf 'Started: %s\n' "$(date --iso-8601=seconds)"
printf 'Host: %s\n' "$(hostname)"
printf 'Allocated memory: %s\n' "${SLURM_MEM_PER_NODE:-unknown}"
printf 'Allocated CPUs: %s\n' "${SLURM_CPUS_ON_NODE:-unknown}"
printf 'Run directory: %s\n' "${ROBO_RUN_DIR}"

# Override the default split/negative balance without modifying the script:
#   ROBO_HELDOUT_FRACTION=0.20 ROBO_NEGATIVES_PER_POSITIVE=3 ... sbatch ...
EXTRACTOR_ARGS=(
  --out-dir "${ROBO_RUN_DIR}"
  --state-db "${ROBO_RUN_DIR}/.robokop_focused_state.sqlite3"
  --timeout 300
  --heldout-fraction "${ROBO_HELDOUT_FRACTION:-0.20}"
  --negatives-per-positive "${ROBO_NEGATIVES_PER_POSITIVE:-1}"
)

# Full per-edge provenance increases response size. It is off by default.
if [[ "${ROBO_INCLUDE_EDGE_PROPERTIES:-0}" == "1" ]]; then
  EXTRACTOR_ARGS+=(--include-edge-properties)
fi

python "${PROJECT_DIR}/robokop_extract_protein_drug_disease.py" "${EXTRACTOR_ARGS[@]}"

printf 'Finished: %s\n' "$(date --iso-8601=seconds)"
