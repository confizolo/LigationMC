#!/bin/bash
# Stage-1 f1 and phi_C (share of cycle mass in the gel) at c_r = 5, c_l = 0.05, L = 800 from the dumped cycle lengths
# (sweep_stage1_cycles, 200 trials), N_ring grid of sweep_stage1_boundary.
#SBATCH --job-name=s1phir
#SBATCH --partition=long
#SBATCH --array=0-60
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs_rouse/p_%A_%a.out
#SBATCH --error=logs_rouse/p_%A_%a.err
set -a; source rouse.env; set +a   # Rouse-merge rates (see rouse.env)
mkdir -p sweep_stage1_cycles200_rouse sweep_stage1_phi200_rouse
NL=$((64 + 16 * SLURM_ARRAY_TASK_ID))
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 vis/stage1_phi_scan.jl 800 5.0 0.05 \
    sweep_stage1_cycles200_rouse/nlin${NL}.csv 1024:128:49152 sweep_stage1_phi200_rouse/nlin${NL}.csv
