#!/bin/bash
# beta = 2 copy of run_stage1_boundary_hi_rouse.sbatch (rouse_b2.env), PRL draft 2026-10-29
# Stage-1 boundary scan, c_l = 0.025: the boundary lies above N_ring = 49,152 for short linears; extend the N_ring range.
#SBATCH --job-name=s1bndhrb2
#SBATCH --partition=long
#SBATCH --array=0-17
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs_rouse_b2/s1bh_%A_%a.out
#SBATCH --error=logs_rouse_b2/s1bh_%A_%a.err
set -a; source rouse_b2.env; set +a   # Rouse-merge rates (see rouse_b2.env)
mkdir -p sweep_stage1_boundary_hi_rouse_b2
NL=$((80 + 16 * SLURM_ARRAY_TASK_ID))
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 vis/stage1_boundary_scan.jl 800 5.0 0.025 200 \
    $NL:16:$NL 49280:256:98304 sweep_stage1_boundary_hi_rouse_b2/ccsr5.0_ccsl0.025_nlin${NL}.csv
