#!/bin/bash
#SBATCH --account=ssi_gen1
#SBATCH --job-name=gtex_proteomic_misid
#SBATCH --array=1-10
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=/home/projects/ssi_gen1/people/dalmiz/Sample_Misassignment_0826/MISID_QC/simulations/logs/gtex_proteomic_misid_%A_%a.out
#SBATCH --error=/home/projects/ssi_gen1/people/dalmiz/Sample_Misassignment_0826/MISID_QC/simulations/logs/gtex_proteomic_misid_%A_%a.err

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
module load r/4.5.1

cd /home/projects/ssi_gen1/people/dalmiz/Sample_Misassignment_0826/MISID_QC
export N_TASKS=30
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

# Extra runner arguments:
#   sbatch --export=ALL,RUN_ARGS="cv_folds=loo mismatch_rate=held_out target_specificity=0.9,0.95,0.99" simulations/run_gtex_proteomic.sh
#   sbatch --export=ALL,RUN_ARGS="cv_folds=loo mismatch_rate=held_out covariate_col=SMTS|SMTSD|batch|tag out=simulations/results/gtex_proteomic_covariates force=TRUE" simulations/run_gtex_proteomic.sh
#   sbatch --export=ALL,RUN_ARGS="cv_folds=loo mismatch_rate=held_out disable_feasibility_gates=TRUE out=simulations/results/gtex_proteomic_nogate force=TRUE" simulations/run_gtex_proteomic.sh
RUN_ARGS="${RUN_ARGS:-cv_folds=5 mismatch_repeats=3 mismatch_rate=held_out target_specificity=0.95 margin_coverage=0.025 min_accuracy=0.9 min_agreement=0 detect_unknown=FALSE}"

# shellcheck disable=SC2086
Rscript simulations/Run_across_GTEX_proteomics_simulations.R \
  task_id="${SLURM_ARRAY_TASK_ID}" n_tasks="${N_TASKS}" ${RUN_ARGS}
