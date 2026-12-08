#!/bin/bash
# Timing pilot for the SI L = 800 map over the L = 80 window (beta = 2): heaviest cell N_ring = 256, N_lin = 160, 2 trials.
#SBATCH --job-name=pilotb2
#SBATCH --partition=long
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs_rouse_b2/pilot_L800small_%j.out
set -a; source rouse_b2.env; set +a
mkdir -p sweep_L800small_pilot_rouse_b2
date
/usr/bin/time -v /home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 src/SweepGelation.jl --L 800.0 --trials 2     --nlin_min 160 --nlin_max 161 --nlin_step 16 --nring_min 256 --nring_max 257 --nring_step 16     --k1 $K1 --k2 $K2 --alpha $ALPHA --nu $NU --beta $BETA --max_steps 10000000000 --out_dir sweep_L800small_pilot_rouse_b2
date
