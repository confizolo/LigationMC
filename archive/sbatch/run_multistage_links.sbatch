#!/bin/bash
# Per-stage link statistics (vis/multistage_link_stats.jl) at L = 300 along the N_ring rows of the boundary minima
# for s <= 1.5 ... 20 (from sweep_multistage): does the merging role of small vs giant cycles change with the stage?
#SBATCH --job-name=mslinks
#SBATCH --partition=long
#SBATCH --array=0-75
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs_multistage_links/msl_%A_%a.out
#SBATCH --error=logs_multistage_links/msl_%A_%a.err
SETS=("5.0 0.05" "10.0 0.05")
ROWS=("16320,9664,4928,2240,1216,704,384" "10688,6720,3328,1600,832,512")
NLINS=($(seq 48 16 640))                        # 38 values
I=$((SLURM_ARRAY_TASK_ID / 38)); SET=(${SETS[$I]}); NL=${NLINS[$((SLURM_ARRAY_TASK_ID % 38))]}
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 vis/multistage_link_stats.jl 300 ${SET[0]} ${SET[1]} 100 30 \
    $NL:16:$NL ${ROWS[$I]} sweep_multistage_links/ccsr${SET[0]}_ccsl${SET[1]}_nlin${NL}.csv
