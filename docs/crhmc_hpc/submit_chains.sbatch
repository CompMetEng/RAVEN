#!/bin/bash
# SLURM job array: one CRHMC chain per array task.
#   sbatch --array=1-64 submit_chains.sbatch
# Adapt the partition, account and module lines to the cluster.
#SBATCH --job-name=crhmc
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/crhmc_%A_%a.out

# Settings of the run (override by exporting before sbatch).
: "${RAVEN_PATH:?set RAVEN_PATH}"
: "${MODEL_FILE:?set MODEL_FILE (yml or mat)}"
: "${FVA_FILE:?set FVA_FILE (from prepare_fva)}"
: "${OUT_DIR:=results/run1}"
: "${N_SAMPLES:=1000}"
: "${N_BURNIN:=200}"
: "${FIXED_WIDTH_TOL:=0.05}"
: "${TAG:=}"

mkdir -p logs "$OUT_DIR"
# module load matlab gurobi   # cluster specific
matlab -batch "addpath('$RAVEN_PATH/docs/crhmc_hpc'); run_chain('$MODEL_FILE','$FVA_FILE',$SLURM_ARRAY_TASK_ID,$N_SAMPLES,$N_BURNIN,$FIXED_WIDTH_TOL,'$OUT_DIR','tag','$TAG')"
