#!/bin/sh
# L=800 on the L=80 grid (N_ring 256-1024, N_lin 32-160, step 16) for the SI box-size convergence maps.
# 100 trials, k2 = 0.177065, mass-based gelation recorded (src/ as of 2026-10-07).
#$ -N L800_grid
#$ -cwd
#$ -l h_rt=48:00:00
#$ -l h_vmem=2G
#$ -pe sharedmem 8
#$ -t 1-441
#$ -o /exports/eddie/scratch/s2469797/6_LigMC/logs_L800/
#$ -e /exports/eddie/scratch/s2469797/6_LigMC/logs_L800/

. /etc/profile.d/modules.sh
module load julia/1.10.4

INDEX=$((SGE_TASK_ID - 1))
NLIN=$((32 + (INDEX % 9) * 16))
NRING=$((256 + (INDEX / 9) * 16))
echo "L=800 task $SGE_TASK_ID: N_lin=$NLIN N_ring=$NRING"; date

julia -t 8 src/SweepGelation.jl --L 800.0 --trials 100 \
    --nlin_min $NLIN --nlin_max $((NLIN + 1)) --nlin_step 16 \
    --nring_min $NRING --nring_max $((NRING + 1)) --nring_step 16 \
    --k1 1.0 --k2 0.177065 --alpha 0.5 --max_steps 10000000000 --resume \
    --out_dir /exports/eddie/scratch/s2469797/6_LigMC/sweep_L800

echo "Finished task $SGE_TASK_ID"; date
