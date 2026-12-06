#!/usr/bin/env bash
# Create/update the focused extractor environment on Longleaf.
# Run once from the repository directory:
#   bash scripts/create_conda_env.sh

set -Eeuo pipefail

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# Reuse the Conda environment from the prior ROBOKOP extraction. The focused
# extractor has the same lightweight Python/SQLite/TLS requirements.
ENV_PREFIX="${ROBO_CONDA_ENV:-/nas/longleaf/home/cleber/conda-envs/robokop-proteome}"

# Start from an available Conda installation. If the cluster changes its module
# names, use `module avail` to identify its supported Miniforge/Conda module.
if ! command -v conda >/dev/null 2>&1; then
  module purge
  module load miniforge 2>/dev/null || module load anaconda 2>/dev/null
fi

CONDA_BASE="$(conda info --base)"
source "${CONDA_BASE}/etc/profile.d/conda.sh"

if [[ -d "${ENV_PREFIX}/conda-meta" ]]; then
  printf 'Using existing environment without changing its packages: %s\n' "${ENV_PREFIX}"
elif [[ -e "${ENV_PREFIX}" ]]; then
  printf 'ERROR: %s exists but is not a Conda environment.\n' "${ENV_PREFIX}" >&2
  exit 2
else
  conda env create --prefix "${ENV_PREFIX}" --file "${PROJECT_DIR}/environment.yml"
fi

conda run --prefix "${ENV_PREFIX}" python --version
conda run --prefix "${ENV_PREFIX}" python -m py_compile \
  "${PROJECT_DIR}/robokop_extract_protein_drug_disease.py"
printf '\nEnvironment ready: %s\n' "${ENV_PREFIX}"
