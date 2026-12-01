#!/bin/bash
#SBATCH --account=ssi_gen1
#SBATCH --job-name=gtex_misid
#SBATCH --array=1-10
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=/home/projects/ssi_gen1/people/dalmiz/Sample_Misassignment_0826/MISID_QC/simulations/logs/gtex_misid_%A_%a.out
#SBATCH --error=/home/projects/ssi_gen1/people/dalmiz/Sample_Misassignment_0826/MISID_QC/simulations/logs/gtex_misid_%A_%a.err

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
set -eo pipefail

# Activate Conda environment
export HOME=/home/projects/ssi_gen1/people/dalmiz
source ~/miniforge3/bin/activate
conda activate jupyter

set -u

cd /home/projects/ssi_gen1/people/dalmiz/Sample_Misassignment_0826/MISID_QC

# Automatically determine task ID and number of tasks
TASK_ID="${SLURM_ARRAY_TASK_ID}"
N_TASKS="${SLURM_ARRAY_TASK_COUNT}"

# One thread per task
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

# Default runner arguments
RUN_ARGS="${RUN_ARGS:-cv_folds=5 mismatch_repeats=3 mismatch_rate=0.1 target_specificity=0.95 margin_coverage=0.025 min_accuracy=0.9 detect_unknown=FALSE min_agreement=0}"

# Print environment and task information
echo "Conda environment: ${CONDA_DEFAULT_ENV}"
echo "Rscript: $(which Rscript)"
echo "Task: ${TASK_ID}/${N_TASKS}"
echo "RUN_ARGS: ${RUN_ARGS}"

# shellcheck disable=SC2086
Rscript simulations/Run_across_GTEX_simulations.R \
  task_id="${SLURM_ARRAY_TASK_ID}" n_tasks="${N_TASKS}" ${RUN_ARGS}
