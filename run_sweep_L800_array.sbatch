#!/bin/bash
#SBATCH --job-name=L800_sweep_arr
#SBATCH --partition=long
#SBATCH --array=1-306
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs_L800/sweep_%A_%a.out
#SBATCH --error=logs_L800/sweep_%A_%a.err

# Load your environment (adjust if needed)
source ~/.bashrc

# Calculate N_lin and N_ring from SLURM_ARRAY_TASK_ID
# N_lin has 9 points (32 to 160, step 16)
# N_ring has 34 points (6144 to 8256, step 64)
INDEX=$((SLURM_ARRAY_TASK_ID - 1))
I_LIN=$((INDEX % 9))
I_RING=$((INDEX / 9))

NLIN=$((32 + I_LIN * 16))
NRING=$((6144 + I_RING * 64))

echo "Starting L=800 Sweep Task $SLURM_ARRAY_TASK_ID: N_lin = $NLIN, N_ring = $NRING"
date

/home/s2469797/.julia-install/julia-1.10.4/bin/julia -t 8 src/SweepGelation.jl \
    --L 800.0 \
    --nlin_min $NLIN \
    --nlin_max $((NLIN + 1)) \
    --nlin_step 16 \
    --nring_min $NRING \
    --nring_max $((NRING + 1)) \
    --nring_step 64 \
    --trials 100 \
    --max_steps 10000000000 \
    --resume \
    --out_dir /storage/cmstore02/groups/TAPLab/fconforto-projects/fconforto-olympic-gels-mc/sweep_L800

echo "Finished Task $SLURM_ARRAY_TASK_ID"
date
