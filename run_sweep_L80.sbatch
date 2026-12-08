#!/bin/bash
#SBATCH --job-name=gel_sweep_L80
#SBATCH --partition=long
#SBATCH --array=1-10
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --output=logs_L80/gel_%A_%a.out
#SBATCH --error=logs_L80/gel_%A_%a.err

source ~/.bashrc

NLIN_VAL=$(( 16 + ($SLURM_ARRAY_TASK_ID - 1) * 16 ))

echo "Starting L=80 Sweep Task $SLURM_ARRAY_TASK_ID with N_lin = $NLIN_VAL"

/home/s2469797/.julia-install/julia-1.10.4/bin/julia -t 8 src/SweepGelation.jl \
    --L 80.0 \
    --nlin_min $NLIN_VAL --nlin_max $((NLIN_VAL + 1)) --nlin_step 16 \
    --nring_min 256 --nring_max 1025 --nring_step 16 \
    --resume \
    --out_dir /storage/cmstore02/groups/TAPLab/fconforto-projects/fconforto-olympic-gels-mc/sweep_L80

echo "Finished L=80 Sweep Task $SLURM_ARRAY_TASK_ID"
