#!/bin/bash
# Figure 4b: true (in-stage) time to gelation along the N_ring = 20,096 row of the L = 800 map, at
# L = 800, 1000, 1200, 1500. Full MC (network), 3 stages per trial (the row gels at stage 1), 48 trials.
# One task per (N_lin, L): 33 x 4 = 132 tasks.
#SBATCH --job-name=rowgel
#SBATCH --partition=long
#SBATCH --array=0-131
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs_row_geltime/rg_%A_%a.out
#SBATCH --error=logs_row_geltime/rg_%A_%a.err
LS=(800 1000 1200 1500)
I=$SLURM_ARRAY_TASK_ID
L=${LS[$((I / 33))]}
NL=$((128 + (I % 33) * 16))
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 src/SweepGelation.jl \
    --L ${L}.0 --trials 48 --n_stages 3 \
    --nlin_min $NL --nlin_max $((NL + 1)) --nlin_step 16 \
    --nring_min 20096 --nring_max 20097 --nring_step 16 \
    --k1 1.0 --k2 0.177065 --alpha 0.5 --max_steps 1000000000000 \
    --out_dir sweep_row_geltime/L${L}_nl${NL}
