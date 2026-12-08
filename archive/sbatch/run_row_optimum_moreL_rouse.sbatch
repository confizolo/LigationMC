#!/bin/bash
# Fig. 4d / S15a (Rouse-merge rates): true in-stage gelation time at the optimal N_lin = 480 on the N_ring = 28,032 row, extra box sizes L = 400-2000,
# 1000 trials, full MC, 3 stages.
#SBATCH --job-name=rowoptr
#SBATCH --partition=long
#SBATCH --array=0-9
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs_rouse/ropt_%A_%a.out
#SBATCH --error=logs_rouse/ropt_%A_%a.err
set -a; source rouse.env; set +a   # Rouse-merge rates (see rouse.env)
mkdir -p sweep_row_opt_rouse
LS=(400 500 600 700 900 1100 1300 1400 1700 2000); L=${LS[$SLURM_ARRAY_TASK_ID]}; NL=480
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 16 src/SweepGelation.jl \
    --L ${L}.0 --trials 1000 --n_stages 3 \
    --nlin_min $NL --nlin_max $((NL + 1)) --nlin_step 16 \
    --nring_min 28032 --nring_max 28033 --nring_step 16 \
    --k1 1.0 --k2 $K2 --alpha $ALPHA --nu $NU --beta $BETA --max_steps 1000000000000 \
    --out_dir sweep_row_opt_rouse/L${L}_nl${NL}
