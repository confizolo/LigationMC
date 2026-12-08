#!/bin/bash
# Pilot: cost and gelation of short linears (N_lin 16-96) on the L = 800 map, before extending Fig. 4a to the left.
#SBATCH --job-name=shortpil
#SBATCH --partition=long
#SBATCH --array=0-7
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs_short_pilot/sp_%A_%a.out
#SBATCH --error=logs_short_pilot/sp_%A_%a.err
NLINS=(16 32 64 96); NRINGS=(20096 6144)
NL=${NLINS[$((SLURM_ARRAY_TASK_ID % 4))]}; NR=${NRINGS[$((SLURM_ARRAY_TASK_ID / 4))]}
date
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 src/SweepGelation.jl \
    --L 800.0 --trials 5 --n_stages 50 \
    --nlin_min $NL --nlin_max $((NL + 1)) --nlin_step 16 \
    --nring_min $NR --nring_max $((NR + 1)) --nring_step 16 \
    --k1 1.0 --k2 0.177065 --alpha 0.5 --max_steps 1000000000000 \
    --out_dir sweep_short_pilot/nr${NR}_nl${NL}
date
