#!/bin/bash
#SBATCH --job-name=rpilot
#SBATCH --partition=long
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs_rouse/pilot_%A_%a.out
#SBATCH --array=0-1
# Cost/feasibility pilot for the L=800 map (Fig 4a/d) with the Rouse-merge model (alpha=1, beta=1.752, k2 fitted
# to MD events, md_rates/fit_rates.json). Old model on Eddie: ~26 min per cell on 8 cores.
NR=(6144 20096); NRING=${NR[$SLURM_ARRAY_TASK_ID]}
date
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 src/SweepGelation.jl \
    --L 800.0 --nlin_min 128 --nlin_max 641 --nlin_step 256 --nring_min $NRING --nring_max $((NRING + 1)) --nring_step 64 \
    --trials 100 --k1 1.0 --k2 0.005274176472242237 --alpha 1.0 --nu 0.5 --beta 1.7522299426162582 \
    --max_steps 10000000000 --resume --out_dir sweep_L800_rouse_pilot
date
