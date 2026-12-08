#!/bin/bash
#SBATCH --job-name=bxval
#SBATCH --partition=long
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=1-00:00:00
#SBATCH --array=0-3
#SBATCH --output=logs_boxsize/val_%A_%a.out
# Adaptive-majorant DSMC vs the original one at L = 800 (200 runs, same seeds as sweep_stage1_row1000).
J=/home/s2469797/.julia-install/julia-1.10.4/bin/julia
CFG=("304 0.608 0" "304 0.608 1" "128 2.227 0" "128 2.227 1")
set -- ${CFG[$SLURM_ARRAY_TASK_ID]}
DSMC_ADAPTIVE=$3 $J --project=src -t 16 vis/boxsize_convergence.jl $1 $2 \
    sweep_boxsize_convergence/validation/nl$1_adaptive$3.csv 200 800
