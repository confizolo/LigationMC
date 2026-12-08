#!/bin/bash
# Weight-average stage-1 cycle length vs N_lin for four linear concentrations (vis/stage1_cycle_lengths.jl), L = 800.
#SBATCH --job-name=cyclen
#SBATCH --partition=long
#SBATCH --array=0-3
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs_stage1_boundary/cl_%A_%a.out
#SBATCH --error=logs_stage1_boundary/cl_%A_%a.err
CL=(0.025 0.05 0.1 0.2); C=${CL[$SLURM_ARRAY_TASK_ID]}
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 16 vis/stage1_cycle_lengths.jl 800 $C 100 64:16:1024 \
    sweep_cycle_lengths/ccsl${C}.csv
