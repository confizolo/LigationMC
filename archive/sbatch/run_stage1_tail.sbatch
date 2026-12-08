#!/bin/bash
#SBATCH --job-name=s1tail
#SBATCH --partition=long
#SBATCH --array=0-1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs_stage1_tail/s1_%A_%a.out
#SBATCH --error=logs_stage1_tail/s1_%A_%a.err
NLINS=(64 128); M80=(6 2)
NL=${NLINS[$SLURM_ARRAY_TASK_ID]}; M=${M80[$SLURM_ARRAY_TASK_ID]}
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 16 vis/stage1_tail_scan.jl $NL $M \
    sweep_stage1_tail/stage1_tail_nlin${NL}.csv 600 800 1000 1200 1500
