#!/bin/bash
#SBATCH --account=ssi_gen1
#SBATCH --job-name=sims_misid
#SBATCH --array=1-10
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --output=/home/projects/ssi_gen1/people/dalmiz/Sample_Misassignment_0826/MISID_QC/simulations/logs/sims_misid_%A_%a.out
#SBATCH --error=/home/projects/ssi_gen1/people/dalmiz/Sample_Misassignment_0826/MISID_QC/simulations/logs/sims_misid_%A_%a.err

# Submit with:  sbatch simulations/run_sims.sh
# (simulations/logs must already exist, or the job fails silently)
# Afterwards:   Rscript simulations/Run_across_simulated_data.R combine=TRUE
#               (writes simulations/results/summary_v2.rds and .csv)
#
# The synthetic scenarios are split
# over 60 array tasks (task k takes scenarios k, k+60, ...). Change
# --array and N_TASKS together; "%25" caps how many tasks run at once. Each task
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
Rscript simulations/Run_across_simulated_data.R \
  task_id="${SLURM_ARRAY_TASK_ID}" n_tasks="${N_TASKS}" ${RUN_ARGS}
