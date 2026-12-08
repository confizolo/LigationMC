#!/bin/bash
# beta = 2 copy of run_stage1_dump_cycles200_rouse.sbatch (rouse_b2.env), PRL draft 2026-10-29
# Stage-1 cycle lengths at the paper's concentrations (c_r = 5, c_l = 0.05), L = 800, same seeds as
# sweep_stage1_boundary: input for the parameter-free random-graph prediction of the stage-1 gel fraction.
#SBATCH --job-name=s1cycrb2
#SBATCH --partition=long
#SBATCH --array=0-60
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs_rouse_b2/c_%A_%a.out
#SBATCH --error=logs_rouse_b2/c_%A_%a.err
set -a; source rouse_b2.env; set +a   # Rouse-merge rates (see rouse_b2.env)
mkdir -p sweep_stage1_cycles200_rouse_b2
NL=$((64 + 16 * SLURM_ARRAY_TASK_ID))
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 vis/stage1_dump_cycles.jl 800 5.0 0.05 200 \
    $NL:16:$NL sweep_stage1_cycles200_rouse_b2/nlin${NL}.csv
