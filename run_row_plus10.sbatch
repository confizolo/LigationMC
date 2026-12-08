#!/bin/bash
# Fig. 4d: gel mass fraction and elapsed time up to gelation + 10 along the N_ring = 20,096 row, L = 800.
# The row gels at stage 1, so 11 stages cover gelation .. +10. 33 N_lin, 200 trials each.
#SBATCH --job-name=row10
#SBATCH --partition=long
#SBATCH --array=0-32
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs_row_geltime/r10_%A_%a.out
#SBATCH --error=logs_row_geltime/r10_%A_%a.err
NL=$((128 + SLURM_ARRAY_TASK_ID * 16))
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 16 src/SweepGelation.jl \
    --L 800.0 --trials 200 --n_stages 11 \
    --nlin_min $NL --nlin_max $((NL + 1)) --nlin_step 16 \
    --nring_min 20096 --nring_max 20097 --nring_step 16 \
    --k1 1.0 --k2 0.177065 --alpha 0.5 --max_steps 1000000000000 \
    --out_dir sweep_row_plus10/L800_nl${NL}
