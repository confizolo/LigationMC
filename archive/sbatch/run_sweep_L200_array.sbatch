#!/bin/bash
#SBATCH --job-name=L200_sweep_arr
#SBATCH --partition=long
#SBATCH --array=1-784
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs_combined/sweep_L200_%A_%a.out
#SBATCH --error=logs_combined/sweep_L200_%A_%a.err

source ~/.bashrc

# N_lin has 16 points (16 to 256, step 16)
# N_ring has 49 points (256 to 1024, step 16)
INDEX=$((SLURM_ARRAY_TASK_ID - 1))
I_LIN=$((INDEX % 16))
I_RING=$((INDEX / 16))

NLIN=$((16 + I_LIN * 16))
NRING=$((256 + I_RING * 16))

echo "Starting L=200 Sweep Task $SLURM_ARRAY_TASK_ID: N_lin = $NLIN, N_ring = $NRING"
date

/home/s2469797/.julia-install/julia-1.10.4/bin/julia -t 8 src/SweepGelation.jl \
    --L 200.0 \
    --nlin_min $NLIN \
    --nlin_max $((NLIN + 1)) \
    --nlin_step 16 \
    --nring_min $NRING \
    --nring_max $((NRING + 1)) \
    --nring_step 16 \
    --trials 1000 \
    --max_steps 10000000000 \
    --resume \
    --out_dir /storage/cmstore02/groups/TAPLab/fconforto-projects/fconforto-olympic-gels-mc/sweep_L200

echo "Finished Task $SLURM_ARRAY_TASK_ID"
date
