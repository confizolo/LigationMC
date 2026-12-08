#!/bin/sh
#$ -N L800_rouse
#$ -cwd
#$ -l h_rt=48:00:00
#$ -l h_vmem=2G
#$ -pe sharedmem 8
#$ -t 1-343
#$ -o /exports/eddie/scratch/s2469797/6_LigMC/logs_L800_rouse/
#$ -e /exports/eddie/scratch/s2469797/6_LigMC/logs_L800_rouse/

. /etc/profile.d/modules.sh
module load julia/1.10.4

# Fig 4a/4d map with the MD-calibrated melt rates (rouse.env; md_rates/fit_rates.json). Needs src/ with the --beta
# option (Simulation.jl / SweepGelation.jl as of 2026-10-13) on Eddie. Same seeds as run_sweep_L800_extended_step64.sh; N_ring range extended.
# Parameter Grid:
# 343 tasks, each task handles one N_ring slice from 6144 to 28032 (step 64); extended above the old 20096 because the
# stage-1 boundary moves up to N_ring ~ 19,400 with these rates (sweep_stage1_boundary_rouse).
# Across all N_lin from 128 to 640 (step 16, 33 points per task).
# Total grid points = 343 * 33 = 11,319 points.
# With --resume, already computed points in sweep_summary.csv will be skipped instantly.

INDEX=$((SGE_TASK_ID - 1))
NRING=$((6144 + INDEX * 64))

echo "Starting L=800 Extended Task $SGE_TASK_ID: N_ring = $NRING"
date

julia -t 8 src/SweepGelation.jl \
    --L 800.0 \
    --nlin_min 128 \
    --nlin_max 641 \
    --nlin_step 16 \
    --nring_min $NRING \
    --nring_max $((NRING + 1)) \
    --nring_step 64 \
    --trials 100 \
    --k1 1.0 \
    --k2 0.005274176472242237 \
    --alpha 1.0 \
    --nu 0.5 \
    --beta 1.7522299426162582 \
    --max_steps 10000000000 \
    --resume \
    --out_dir /exports/eddie/scratch/s2469797/6_LigMC/sweep_L800_rouse

echo "Finished Task $SGE_TASK_ID"
date
