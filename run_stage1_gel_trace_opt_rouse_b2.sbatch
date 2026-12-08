#!/bin/bash
# SI stage-1 kinetics (fig si-15) with beta = 2 at the minimum of the stage-1 boundary (read from the finished
# sweep_stage1_boundary_rouse_b2 by vis/b2_optimum.py), for L = 800, 2000, 4000 (200, 100, 50 runs).
#SBATCH --job-name=traceb2
#SBATCH --partition=long
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=3-00:00:00
#SBATCH --array=0-2
#SBATCH --output=logs_rouse_b2/trace_%A_%a.out
set -a; source rouse_b2.env; set +a
read NL NR < <(python3 vis/b2_optimum.py sweep_stage1_boundary_rouse_b2 | tail -1)
LS=(800 2000 4000); TR=(200 100 50)
L=${LS[$SLURM_ARRAY_TASK_ID]}; T=${TR[$SLURM_ARRAY_TASK_ID]}
echo "optimum N_lin=$NL N_ring=$NR, L=$L, trials=$T"
mkdir -p sweep_stage1_gel_trace_rows
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 16 vis/stage1_gel_trace_rows.jl $L 5.0 0.05 $T $NL $NR     sweep_stage1_gel_trace_rows/rouse_b2_L${L}_nlin${NL}_nr${NR}.csv
