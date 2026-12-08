#!/bin/sh
#$ -N L800_ext
#$ -cwd
#$ -l h_rt=48:00:00
#$ -l h_vmem=2G
#$ -pe sharedmem 8
#$ -t 1-873
#$ -o /exports/eddie/scratch/s2469797/6_LigMC/logs_L800_ext/
#$ -e /exports/eddie/scratch/s2469797/6_LigMC/logs_L800_ext/

. /etc/profile.d/modules.sh
module load julia/1.10.4

# Parameter Grid:
# 873 tasks, each task handles one N_ring slice from 6144 to 20096 (step 16)
# Across all N_lin from 128 to 640 (step 16, 33 points per task).
# Total grid points = 873 * 33 = 28,809 points.
# With --resume, already computed points in sweep_summary.csv will be skipped instantly.

INDEX=$((SGE_TASK_ID - 1))
NRING=$((6144 + INDEX * 16))

echo "Starting L=800 Extended Task $SGE_TASK_ID: N_ring = $NRING"
date

julia -t 8 src/SweepGelation.jl \
    --L 800.0 \
    --nlin_min 128 \
    --nlin_max 641 \
    --nlin_step 16 \
    --nring_min $NRING \
    --nring_max $((NRING + 1)) \
    --nring_step 16 \
    --trials 100 \
    --k1 1.0 \
    --k2 0.177065 \
    --alpha 0.5 \
    --max_steps 10000000000 \
    --resume \
    --out_dir /exports/eddie/scratch/s2469797/6_LigMC/sweep_L800_optB

echo "Finished Task $SGE_TASK_ID"
date
