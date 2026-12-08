#!/bin/sh
#$ -N L800_dense
#$ -cwd
#$ -l h_rt=12:00:00
#$ -l h_vmem=2G
#$ -pe sharedmem 8
#$ -t 1-539
#$ -o /exports/eddie/scratch/s2469797/6_LigMC/logs_L800/
#$ -e /exports/eddie/scratch/s2469797/6_LigMC/logs_L800/

. /etc/profile.d/modules.sh
module load julia/1.10.4

# Grid indexing:
# N_lin has 11 points (96 to 256, step 16)
# N_ring has 49 points (256 to 1024, step 16)
# Total tasks = 11 * 49 = 539
INDEX=$((SGE_TASK_ID - 1))
I_LIN=$((INDEX % 11))
I_RING=$((INDEX / 11))

NLIN=$((96 + I_LIN * 16))
NRING=$((256 + I_RING * 16))

echo "Starting L=800 Dense Task $SGE_TASK_ID: N_lin = $NLIN, N_ring = $NRING"
date

julia -t 8 src/SweepGelation.jl \
    --L 800.0 \
    --trials 100 \
    --nlin_min $NLIN \
    --nlin_max $((NLIN + 1)) \
    --nlin_step 16 \
    --nring_min $NRING \
    --nring_max $((NRING + 1)) \
    --nring_step 16 \
    --k1 1.0 \
    --k2 0.177065 \
    --alpha 0.5 \
    --resume \
    --out_dir /exports/eddie/scratch/s2469797/6_LigMC/sweep_L800

echo "Finished Task $SGE_TASK_ID"
date
