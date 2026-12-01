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

set -euo pipefail
module load r/4.5.1

cd /home/projects/ssi_gen1/people/dalmiz/Sample_Misassignment_0826/MISID_QC   # repo root on the cluster; the scripts use paths relative to it
export N_TASKS=30
# One thread per task: the parallelism is the array.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

# Extra runner arguments:
#   sbatch --export=ALL,RUN_ARGS="cv_folds=loo mismatch_rate=held_out mismatch_repeats=3 detect_unknown=TRUE" simulations/run_gtex.sh
#   sbatch --export=ALL,RUN_ARGS="cv_folds=loo target_specificity=0.9,0.95,0.99 subset=rep==1" simulations/run_gtex.sh
#   sbatch --export=ALL,RUN_ARGS="cv_folds=loo mismatch_rate=held_out covariate_col=SMTS out=simulations/results_covariates_gtex force=TRUE" simulations/run_gtex.sh
#   sbatch --export=ALL,RUN_ARGS="cv_folds=loo mismatch_rate=held_out disable_feasibility_gates=TRUE out=simulations/results_nogate_gtex" simulations/run_gtex.sh
RUN_ARGS="${RUN_ARGS:-cv_folds=5 mismatch_repeats=3 mismatch_rate=0.1 target_specificity=0.95 margin_coverage=0.025 min_accuracy=0.9 detect_unknown=FALSE min_agreement=0}"

# shellcheck disable=SC2086
Rscript simulations/Run_across_GTEX_simulations.R \
  task_id="${SLURM_ARRAY_TASK_ID}" n_tasks="${N_TASKS}" ${RUN_ARGS}
