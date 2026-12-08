#!/bin/bash
# Figure 4b: stage-1 duration (= time to gelation for systems gelling at stage 1) along the N_ring = 20,096 row
# of the L = 800 map, at L = 800, 1000, 1200, 1500. One task per N_lin; M_lin from the L = 800 map, scaled by volume.
#SBATCH --job-name=s1row1kr
#SBATCH --partition=long
#SBATCH --array=0-32
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs_rouse/s1row1k_%A_%a.out
#SBATCH --error=logs_rouse/s1row1k_%A_%a.err
set -a; source rouse.env; set +a   # Rouse-merge rates (see rouse.env)
mkdir -p sweep_stage1_row1000_rouse
PAIRS=($(cat sweep_stage1_tail/row_mlin_L800.txt))
P=${PAIRS[$SLURM_ARRAY_TASK_ID]}
NL=${P%%:*}; M800=${P#*:}
M80=$(python3 -c "print($M800 / 1000)")   # linears per L=80 box (stage1_tail_scan.jl scales by (L/80)^3)
S1_TRIALS=1000 /home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 16 vis/stage1_tail_scan.jl $NL $M80 \
    sweep_stage1_row1000_rouse/stage1_row_nlin${NL}.csv 800 1000 1200 1500
