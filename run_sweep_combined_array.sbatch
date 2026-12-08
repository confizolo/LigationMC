#!/bin/bash
#SBATCH --job-name=gel_sweep_L200
#SBATCH --partition=long
#SBATCH --array=1-125
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=logs_combined/gel_comb_%A_%a.out
#SBATCH --error=logs_combined/gel_comb_%A_%a.err

# Load your environment (adjust if needed)
source ~/.bashrc

# SLURM_ARRAY_TASK_ID goes from 1 to 125
# N_lin = 32 + (ID - 1) * 8. This covers 32 to 1024 in steps of 8.
NLIN_VAL=$(( 32 + ($SLURM_ARRAY_TASK_ID - 1) * 8 ))

echo "Starting Combined Sweep Task $SLURM_ARRAY_TASK_ID with N_lin = $NLIN_VAL"
date

# Determine if this N_lin is inside the zoom region (<= 256)
if [ $NLIN_VAL -le 256 ]; then
    # INSIDE zoom N_lin region:
    # 1. We want N_ring < 3072 at coarse step 16
    /home/s2469797/.julia-install/julia-1.10.4/bin/julia -t 8 src/SweepGelation.jl \
        --nlin_min $NLIN_VAL --nlin_max $((NLIN_VAL + 1)) --nlin_step 8 \
        --nring_min 256 --nring_max 3071 --nring_step 16 \
        --resume \
        --out_dir /storage/cmstore02/groups/TAPLab/fconforto-projects/fconforto-olympic-gels-mc/sweep_L200

    # 2. We want N_ring >= 3072 at zoom step 8
    /home/s2469797/.julia-install/julia-1.10.4/bin/julia -t 8 src/SweepGelation.jl \
        --nlin_min $NLIN_VAL --nlin_max $((NLIN_VAL + 1)) --nlin_step 8 \
        --nring_min 3072 --nring_max 6145 --nring_step 8 \
        --resume \
        --out_dir /storage/cmstore02/groups/TAPLab/fconforto-projects/fconforto-olympic-gels-mc/sweep_L200
else
    # OUTSIDE zoom N_lin region:
    # We only want to run N_lin if it's a multiple of 16 (coarse step)
    if [ $(( $NLIN_VAL % 16 )) -eq 0 ]; then
        /home/s2469797/.julia-install/julia-1.10.4/bin/julia -t 8 src/SweepGelation.jl \
            --nlin_min $NLIN_VAL --nlin_max $((NLIN_VAL + 1)) --nlin_step 16 \
            --nring_min 256 --nring_max 6145 --nring_step 16 \
            --resume \
            --out_dir /storage/cmstore02/groups/TAPLab/fconforto-projects/fconforto-olympic-gels-mc/sweep_L200
    else
        echo "N_lin $NLIN_VAL is outside zoom region and not a multiple of 16. Skipping."
    fi
fi

echo "Finished Combined Sweep Task $SLURM_ARRAY_TASK_ID"
date
