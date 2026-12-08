#!/bin/bash
#SBATCH --job-name=s1bmod
#SBATCH --partition=long
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=2-00:00:00
#SBATCH --array=0-29
#SBATCH --output=logs_boxsize/s1b_%A_%a.out
# Stage-1 boundary scan (c_r = 5, c_l = 0.05, L = 800, 200 runs) with alternative rate laws, set through the
# environment (MODEL tag, K2, ALPHA, BETA, NE; see vis/stage1_boundary_scan.jl). Adaptive-majorant DSMC.
NLINS=($(seq 96 32 1024))                       # 30 values
NL=${NLINS[$SLURM_ARRAY_TASK_ID]}
mkdir -p sweep_stage1_boundary_$MODEL
DSMC_ADAPTIVE=1 /home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 vis/stage1_boundary_scan.jl 800 5.0 0.05 200 \
    $NL:16:$NL 1024:128:49152 sweep_stage1_boundary_$MODEL/ccsr5.0_ccsl0.05_nlin${NL}.csv
