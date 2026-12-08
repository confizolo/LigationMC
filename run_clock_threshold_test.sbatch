#!/bin/bash
# Which stage-time threshold (50/80/90/95% of linear mass cyclised, or all) gives a box-size independent
# gelation time? Four anti-diagonal systems x L = 80..800, 20 trials, new clock (src/ as of 2026-10-07).
#SBATCH --job-name=clock_test
#SBATCH --partition=long
#SBATCH --array=0-19
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs_clocktest/ct_%A_%a.out
#SBATCH --error=logs_clocktest/ct_%A_%a.err

LS=(80 160 300 600 800)
NRINGS=(1024 768 512 256)
NLINS=(64 96 128 160)
L=${LS[$((SLURM_ARRAY_TASK_ID / 4))]}
NRING=${NRINGS[$((SLURM_ARRAY_TASK_ID % 4))]}
NLIN=${NLINS[$((SLURM_ARRAY_TASK_ID % 4))]}
echo "L=$L N_ring=$NRING N_lin=$NLIN"; date
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 src/SweepGelation.jl \
    --L ${L}.0 --trials 20 \
    --nlin_min $NLIN --nlin_max $((NLIN + 1)) --nlin_step 16 \
    --nring_min $NRING --nring_max $((NRING + 1)) --nring_step 16 \
    --k1 1.0 --k2 0.177065 --alpha 0.5 --max_steps 10000000000 \
    --out_dir sweep_clocktest/L${L}_nr${NRING}_nl${NLIN}
date
