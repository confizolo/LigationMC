#!/bin/bash
# Quick look: stage-1 phi_C on a coarse N_ring grid for a few N_lin, Rouse-merge rates (full scan: run_stage1_phi200_rouse).
#SBATCH --job-name=phiq
#SBATCH --partition=long
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=logs_rouse/phiq_%A_%a.out
#SBATCH --array=0-5
set -a; source rouse.env; set +a
NLS=(128 192 304 480 704 1024); NL=${NLS[$SLURM_ARRAY_TASK_ID]}
mkdir -p sweep_stage1_phi_quick_rouse
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 vis/stage1_phi_scan.jl 800 5.0 0.05 \
    sweep_stage1_cycles200_rouse/nlin${NL}.csv 4096:4096:40960 sweep_stage1_phi_quick_rouse/nlin${NL}.csv
