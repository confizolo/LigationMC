#!/bin/bash
# beta = 2 copy of run_multistage_boundary_rouse.sbatch (rouse_b2.env), PRL draft 2026-10-29
# Is the minimum of every gelation-stage boundary (stage s -> s+1) at a fixed cumulative number of links per primary
# ring? Fast multi-stage scan (vis/multistage_boundary_scan.jl) at L = 300 for six ring / linear concentrations.
#SBATCH --job-name=msbndrb2
#SBATCH --partition=long
#SBATCH --array=0-233
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs_rouse_b2/ms_%A_%a.out
#SBATCH --error=logs_rouse_b2/ms_%A_%a.err
set -a; source rouse_b2.env; set +a   # Rouse-merge rates (see rouse_b2.env)
mkdir -p sweep_multistage_rouse_b2
SETS=("5.0 0.025" "5.0 0.05" "5.0 0.1" "5.0 0.2" "2.5 0.05" "10.0 0.05")
NLINS=($(seq 32 16 640))                        # 39 values
SET=(${SETS[$((SLURM_ARRAY_TASK_ID / 39))]}); NL=${NLINS[$((SLURM_ARRAY_TASK_ID % 39))]}
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 vis/multistage_boundary_scan.jl 300 ${SET[0]} ${SET[1]} 100 60 \
    $NL:16:$NL 256:64:16384 sweep_multistage_rouse_b2/ccsr${SET[0]}_ccsl${SET[1]}_nlin${NL}.csv
