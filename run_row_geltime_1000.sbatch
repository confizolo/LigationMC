#!/bin/bash
# Fig. 4b box plots: true (in-stage) time to gelation, N_ring = 20,096 row, 6 N_lin x L = 800/1000/1200/1500,
# 1000 trials, full MC, 3 stages per trial (the row gels at stage 1).
#SBATCH --job-name=rowgel1k
#SBATCH --partition=long
#SBATCH --array=0-23
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs_row_geltime/rg1k_%A_%a.out
#SBATCH --error=logs_row_geltime/rg1k_%A_%a.err
LS=(800 1000 1200 1500); NLINS=(128 192 256 384 512 640)
L=${LS[$((SLURM_ARRAY_TASK_ID / 6))]}; NL=${NLINS[$((SLURM_ARRAY_TASK_ID % 6))]}
date
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 16 src/SweepGelation.jl \
    --L ${L}.0 --trials 1000 --n_stages 3 \
    --nlin_min $NL --nlin_max $((NL + 1)) --nlin_step 16 \
    --nring_min 20096 --nring_max 20097 --nring_step 16 \
    --k1 1.0 --k2 0.177065 --alpha 0.5 --max_steps 1000000000000 \
    --out_dir sweep_row_geltime1000/L${L}_nl${NL}
date
