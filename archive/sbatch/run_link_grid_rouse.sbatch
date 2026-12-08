#!/bin/bash
# Scaling of the stage-1 connectivity with N_lin and N_ring: link statistics (vis/stage1_link_stats.jl) on a 2D grid
# at L = 800 for three concentration sets; one task per (set, N_lin).
#SBATCH --job-name=lgridr
#SBATCH --partition=long
#SBATCH --array=0-182
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs_rouse/lg_%A_%a.out
#SBATCH --error=logs_rouse/lg_%A_%a.err
set -a; source rouse.env; set +a   # Rouse-merge rates (see rouse.env)
mkdir -p sweep_link_grid_rouse
SETS=("5.0 0.05" "5.0 0.1" "2.5 0.05")
SET=(${SETS[$((SLURM_ARRAY_TASK_ID / 61))]}); NL=$((64 + 16 * (SLURM_ARRAY_TASK_ID % 61)))
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 vis/stage1_link_stats.jl 800 ${SET[0]} ${SET[1]} 100 \
    $NL:16:$NL 2048:1024:40960 sweep_link_grid_rouse/ccsr${SET[0]}_ccsl${SET[1]}_nlin${NL}.csv
