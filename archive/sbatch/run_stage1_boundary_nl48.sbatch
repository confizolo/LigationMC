#!/bin/bash
# Stage-1 boundary scan, c_l = 0.2: N_lin = 48 timed out at 1 day; rerun with 3 days to resolve the left side of the minimum.
#SBATCH --job-name=s1bnd48
#SBATCH --partition=long
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs_stage1_boundary/s1b48_%j.out
#SBATCH --error=logs_stage1_boundary/s1b48_%j.err
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 16 vis/stage1_boundary_scan.jl 800 5.0 0.2 200 \
    48:16:48 256:32:4096 sweep_stage1_boundary_fine/ccsr5.0_ccsl0.2_nlin48.csv
