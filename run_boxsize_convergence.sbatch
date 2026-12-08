#!/bin/bash
#SBATCH --job-name=bxconv
#SBATCH --partition=long
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs_boxsize/conv_%A_%a.out
# Stage-1 duration vs box size, current model (A), adaptive-majorant DSMC, 100 runs per L.
# One task per (N_lin, L); MODEL tag only labels the output directory.
J=/home/s2469797/.julia-install/julia-1.10.4/bin/julia
MODEL=${MODEL:-A}
LS=(800 1200 2000 3000 4000 6000 8000)
NLS=("128 2.227" "304 0.608")
set -- ${NLS[$((SLURM_ARRAY_TASK_ID / ${#LS[@]}))]}
L=${LS[$((SLURM_ARRAY_TASK_ID % ${#LS[@]}))]}
mkdir -p sweep_boxsize_convergence/$MODEL
$J --project=src -t 16 vis/boxsize_convergence.jl $1 $2 sweep_boxsize_convergence/$MODEL/nl$1_L$L.csv 100 $L
