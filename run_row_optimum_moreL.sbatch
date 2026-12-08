#!/bin/bash
# Fig. 4d: true in-stage gelation time at the optimal N_lin = 304 on the N_ring = 20,096 row, extra box sizes L = 400-2000,
# 1000 trials, full MC, 3 stages.
#SBATCH --job-name=rowopt
#SBATCH --partition=long
#SBATCH --array=0-9
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs_row_geltime/ropt_%A_%a.out
#SBATCH --error=logs_row_geltime/ropt_%A_%a.err
LS=(400 500 600 700 900 1100 1300 1400 1700 2000); L=${LS[$SLURM_ARRAY_TASK_ID]}; NL=304
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 16 src/SweepGelation.jl \
    --L ${L}.0 --trials 1000 --n_stages 3 \
    --nlin_min $NL --nlin_max $((NL + 1)) --nlin_step 16 \
    --nring_min 20096 --nring_max 20097 --nring_step 16 \
    --k1 1.0 --k2 0.177065 --alpha 0.5 --max_steps 1000000000000 \
    --out_dir sweep_row_opt/L${L}_nl${NL}
