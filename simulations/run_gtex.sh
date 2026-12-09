#!/bin/bash
#SBATCH --account=ssi_gen1
#SBATCH --job-name=gtex_misid
#SBATCH --array=1-30
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=simulations/logs/gtex_misid_%A_%a.out
#SBATCH --error=simulations/logs/gtex_misid_%A_%a.err

# Submit with:  sbatch simulations/run_gtex.sh
# (simulations/logs must already exist, or the job fails silently)
# Afterwards:   Rscript simulations/Aggregate_gtex_results.R
#
# Random tissue sets and mislabel rates 0 to 0.4 are split over 30 array tasks.
# Change --array and
# N_TASKS together; "%15" caps how many tasks run at once. A task that is
# requeued or times out resumes, because finished scenarios are skipped.
# The default run is the primary config only (5-fold CV, 3 label-swap repeats,
# margin_coverage 0.025, target_specificity 0.95, mismatch_rate 0.1,
# detect_unknown FALSE). Run one-at-a-time sweeps on a subset afterwards.
# Setting RUN_ARGS replaces the default entirely. The agreement gate is off
# (min_agreement=0); first_pass_agreement is recorded for each scenario. Finished
# configs are skipped, so use a new out= directory or force=TRUE after a code change.
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CONDA_ROOT="${CONDA_ROOT:-${HOME}/miniforge3}"
CONDA_ENV="${CONDA_ENV:-jupyter}"
mkdir -p "${REPO_ROOT}/simulations/logs"

source "${CONDA_ROOT}/bin/activate"
conda activate "${CONDA_ENV}"

cd "${REPO_ROOT}"

# Automatically determine task ID and number of tasks
TASK_ID="${SLURM_ARRAY_TASK_ID}"
N_TASKS="${SLURM_ARRAY_TASK_COUNT}"

# One thread per task
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

# Default runner arguments
SCENARIOS_FILE="${SCENARIOS_FILE:-simulations/results/gtex_scenarios.rds}"
if [[ -n "${GTEX_VST_FILE:-}" ]]; then
  :
elif [[ -n "${GTEX_DATA_DIR:-}" ]]; then
  GTEX_VST_FILE="${GTEX_DATA_DIR}/GTEx_v11_VST.rds"
else
  GTEX_VST_FILE="GTEX/data/GTEx_v11_VST.rds"
fi
OUT_DIR="${OUT_DIR:-simulations/results}"
PACKAGE_ARGS="${RUN_ARGS:-cv_folds=5 mismatch_repeats=3 mismatch_rate=held_out target_specificity=0.95 margin_coverage=0.025 min_accuracy=0.9 detect_unknown=FALSE min_agreement=0 min_correction_samples=3}"

# Print environment and task information
echo "Conda environment: ${CONDA_DEFAULT_ENV}"
echo "Rscript: $(which Rscript)"
echo "Task: ${TASK_ID}/${N_TASKS}"
echo "SCENARIOS_FILE: ${SCENARIOS_FILE}"
echo "GTEX_VST_FILE: ${GTEX_VST_FILE}"
echo "OUT_DIR: ${OUT_DIR}"
echo "RUN_ARGS: ${PACKAGE_ARGS}"

# shellcheck disable=SC2086
Rscript simulations/Run_across_GTEX_simulations.R \
  task_id="${TASK_ID}" n_tasks="${N_TASKS}" \
  scenarios_file="${SCENARIOS_FILE}" expr="${GTEX_VST_FILE}" out="${OUT_DIR}" ${PACKAGE_ARGS}
