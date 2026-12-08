#!/bin/bash
# SI S9b: fast multistage scan vs full MC at L = 200, N_lin = 96 (100 runs, 60 stages), Rouse-merge rates.
#SBATCH --job-name=msvalr
#SBATCH --partition=long
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs_rouse/msval_%j.out
set -a; source rouse.env; set +a
mkdir -p sweep_multistage_validation_rouse
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 vis/multistage_boundary_scan.jl 200 5.0 0.05 100 60 \
    96:16:96 256:128:1024 sweep_multistage_validation_rouse/L200_nlin96.csv
