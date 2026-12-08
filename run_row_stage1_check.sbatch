#!/bin/bash
# Does the N_ring = 20,096 row still gel at stage 1 at L = 1500? Full MC, 3 N_lin values, 20 trials.
#SBATCH --job-name=rowchk
#SBATCH --partition=long
#SBATCH --array=0-2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs_row_check/rc_%A_%a.out
#SBATCH --error=logs_row_check/rc_%A_%a.err
NLINS=(128 320 640)
NL=${NLINS[$SLURM_ARRAY_TASK_ID]}
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 16 src/SweepGelation.jl \
    --L 1500.0 --trials 20 \
    --nlin_min $NL --nlin_max $((NL + 1)) --nlin_step 16 \
    --nring_min 20096 --nring_max 20097 --nring_step 16 \
    --k1 1.0 --k2 0.177065 --alpha 0.5 --max_steps 1000000000000 \
    --out_dir sweep_row_check/L1500_nr20096_nl${NL}
