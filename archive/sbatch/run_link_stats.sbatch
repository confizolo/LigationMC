#!/bin/bash
# How are primary rings connected at the end of stage 1? Threaded share, distinct primary-primary pairs and
# non-redundant primary merges (vis/stage1_link_stats.jl) along three N_ring rows at L = 800, c_r = 5, c_l = 0.05.
#SBATCH --job-name=lstat
#SBATCH --partition=long
#SBATCH --array=0-60
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs_stage1_boundary/ls_%A_%a.out
#SBATCH --error=logs_stage1_boundary/ls_%A_%a.err
NL=$((64 + 16 * SLURM_ARRAY_TASK_ID))
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 vis/stage1_link_stats.jl 800 5.0 0.05 200 \
    $NL:16:$NL 13440:3328:20096 sweep_link_stats/nlin${NL}.csv
