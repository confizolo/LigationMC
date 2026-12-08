#!/bin/bash
# beta = 2 copy of run_stage1_boundary_fine_rouse.sbatch (rouse_b2.env), PRL draft 2026-10-29
# Is the stage-1 boundary minimum always at M_lin = M_ring? Fast stage-1 scan (vis/stage1_boundary_scan.jl) at L = 800
# for several ring / linear concentrations; one task per (concentration set, N_lin).
#SBATCH --job-name=s1bndfrb2
#SBATCH --partition=long
#SBATCH --array=0-185
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs_rouse_b2/s1b_%A_%a.out
#SBATCH --error=logs_rouse_b2/s1b_%A_%a.err
set -a; source rouse_b2.env; set +a   # Rouse-merge rates (see rouse_b2.env)
mkdir -p sweep_stage1_boundary_fine_rouse_b2
SETS=("5.0 0.1" "5.0 0.2" "10.0 0.05")
NLINS=($(seq 48 16 1024))                       # 62 values
SET=(${SETS[$((SLURM_ARRAY_TASK_ID / 62))]}); NL=${NLINS[$((SLURM_ARRAY_TASK_ID % 62))]}
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 vis/stage1_boundary_scan.jl 800 ${SET[0]} ${SET[1]} 200 \
    $NL:16:$NL 256:32:12288 sweep_stage1_boundary_fine_rouse_b2/ccsr${SET[0]}_ccsl${SET[1]}_nlin${NL}.csv
