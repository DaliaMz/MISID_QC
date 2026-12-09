#!/bin/bash
#SBATCH --account=ssi_gen1
#SBATCH --job-name=gtex_proteomic_misid
#SBATCH --array=1-10
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=simulations/logs/gtex_proteomic_misid_%A_%a.out
#SBATCH --error=simulations/logs/gtex_proteomic_misid_%A_%a.err

# Submit with:
#   sbatch simulations/run_gtex_proteomic.sh
# Afterwards:
#   Rscript simulations/Run_across_GTEX_proteomics_simulations.R combine=TRUE
#   Use the same out= directory used by RUN_ARGS.
#
# The scenario bundle is created first with:
#   Rscript simulations/Simulate_proteomics_from_GTEX_grid.R
#
# Default:
#   30 array tasks
#   5-fold CV
#   3 mismatch repeats
#   held-out mismatch rate
#   target specificity 0.95
#   min accuracy 0.90
#   min agreement 0
#   unknown detection off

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
SCENARIOS_FILE="${SCENARIOS_FILE:-simulations/results/gtex_proteomics_scenarios.rds}"
PROTEOMICS_EXPR="${GTEX_PROTEOMICS_EXPR:-}"
OUT_DIR="${OUT_DIR:-simulations/results/gtex_proteomics}"
PACKAGE_ARGS="${RUN_ARGS:-cv_folds=5 mismatch_repeats=3 mismatch_rate=held_out target_specificity=0.95 margin_coverage=0.025 min_accuracy=0.9 detect_unknown=FALSE min_agreement=0 min_correction_samples=3}"

# Print environment and task information
echo "Conda environment: ${CONDA_DEFAULT_ENV}"
echo "Rscript: $(which Rscript)"
echo "Task: ${TASK_ID}/${N_TASKS}"
echo "SCENARIOS_FILE: ${SCENARIOS_FILE}"
echo "PROTEOMICS_EXPR: ${PROTEOMICS_EXPR:-bundle}"
echo "OUT_DIR: ${OUT_DIR}"
echo "RUN_ARGS: ${PACKAGE_ARGS}"

# shellcheck disable=SC2086
Rscript simulations/Run_across_GTEX_proteomics_simulations.R \
  task_id="${TASK_ID}" n_tasks="${N_TASKS}" \
  scenarios_file="${SCENARIOS_FILE}" expr="${PROTEOMICS_EXPR}" out="${OUT_DIR}" ${PACKAGE_ARGS}
