#!/bin/bash
#SBATCH --account=ssi_gen1
#SBATCH --job-name=sims_misid
#SBATCH --array=1-60
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --output=simulations/logs/sims_misid_%A_%a.out
#SBATCH --error=simulations/logs/sims_misid_%A_%a.err

# Submit with:  sbatch simulations/run_sims.sh
# (simulations/logs must already exist, or the job fails silently)
# Afterwards:   Rscript simulations/Run_across_simulated_data.R combine=TRUE
#               (writes simulations/results/summary_v2.rds and .csv)
#
# The synthetic scenarios are split over 60 array tasks. Change --array and
# SLURM_ARRAY_TASK_COUNT together; each task
# writes its own row files, so tasks never write to the same file, and a task
# that is requeued or times out resumes because finished scenarios are skipped.
# Each task reads the whole simulated dataset file once, hence the memory request.
#
# The default run is the primary config only (5-fold CV, 3 label-swap repeats,
# target_specificity 0.95, mismatch_rate 0.1) with the agreement gate off
# (min_agreement=0);
# first_pass_agreement is recorded per scenario. Finished configs are skipped,
# so use a new out= directory or force=TRUE after a code change. Setting RUN_ARGS
# replaces the default arguments entirely.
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
INPUT_FILE="${INPUT_FILE:-simulations/results/simulated_datasets_v2.rds}"
OUT_DIR="${OUT_DIR:-simulations/results}"
PACKAGE_ARGS="${RUN_ARGS:-cv_folds=5 mismatch_repeats=3 mismatch_rate=held_out target_specificity=0.95 margin_coverage=0.025 min_accuracy=0.9 detect_unknown=FALSE min_agreement=0 min_correction_samples=3}"

# Print environment and task information
echo "Conda environment: ${CONDA_DEFAULT_ENV}"
echo "Rscript: $(which Rscript)"
echo "Task: ${TASK_ID}/${N_TASKS}"
echo "INPUT_FILE: ${INPUT_FILE}"
echo "OUT_DIR: ${OUT_DIR}"
echo "RUN_ARGS: ${PACKAGE_ARGS}"

# shellcheck disable=SC2086
Rscript simulations/Run_across_simulated_data.R \
  task_id="${TASK_ID}" n_tasks="${N_TASKS}" \
  input="${INPUT_FILE}" out="${OUT_DIR}" ${PACKAGE_ARGS}
