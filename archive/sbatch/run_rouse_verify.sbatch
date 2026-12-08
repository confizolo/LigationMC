#!/bin/bash
#SBATCH --job-name=rverify
#SBATCH --partition=long
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=logs_rouse/verify_%A_%a.out
#SBATCH --array=0-1
# Defaults (no rate env) must reproduce existing data bit-for-bit after the rate plumbing changes.
J="/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8"
case $SLURM_ARRAY_TASK_ID in
0) $J vis/stage1_cycle_lengths.jl 800 0.05 100 320:16:336 logs_rouse/verify_cycle_lengths.csv ;;
1) cd ../paper_figures && MODEL_TAG=verify $J --project=../6_LigMC/src generate_mc_valence_at_stage_k2_0177.jl 20 ;;
esac
