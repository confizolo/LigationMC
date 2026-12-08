#!/bin/sh
#$ -N L800_s16
#$ -cwd
#$ -l h_rt=48:00:00
#$ -l h_vmem=2G
#$ -pe sharedmem 8
#$ -t 1-3325
#$ -o /exports/eddie/scratch/s2469797/6_LigMC/logs_L800_optB/
#$ -e /exports/eddie/scratch/s2469797/6_LigMC/logs_L800_optB/

. /etc/profile.d/modules.sh
module load julia/1.10.4

# Parameter Grid:
# N_lin: 25 points (128 to 512, step 16)
# N_ring: 133 points (6144 to 8256, step 16)
# Total tasks = 25 * 133 = 3325
INDEX=$((SGE_TASK_ID - 1))
I_LIN=$((INDEX % 25))
I_RING=$((INDEX / 25))

NLIN=$((128 + I_LIN * 16))
NRING=$((6144 + I_RING * 16))

echo Starting L=800 Step 16 Task $SGE_TASK_ID: N_lin = $NLIN, N_ring = $NRING
date

julia -t 8 src/SweepGelation.jl \
    --L 800.0 \
    --nlin_min $NLIN \
    --nlin_max $((NLIN + 1)) \
    --nlin_step 16 \
    --nring_min $NRING \
    --nring_max $((NRING + 1)) \
    --nring_step 16 \
    --trials 100 \
    --k1 1.0 \
    --k2 0.115598 \
    --alpha 0.5 \
    --max_steps 10000000000 \
    --resume \
    --out_dir /exports/eddie/scratch/s2469797/6_LigMC/sweep_L800_optB

echo Finished Task $SGE_TASK_ID
date
