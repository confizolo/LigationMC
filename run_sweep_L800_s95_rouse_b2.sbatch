#!/bin/bash
# SI S8: gelation-stage map at L = 800 with every stage stopped at 95% of the linear-polymer mass cyclised
# (STOP_FRAC, separate source copy src_stopfrac/; production src/ unchanged), beta = 2; coarse grid of the Fig. 4A map: N_ring 6144-28032 step 256 (one task per
# N_ring), N_lin 128-640 step 32; 100 runs, 100 stages.
#SBATCH --job-name=L8s95b2
#SBATCH --partition=long
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=3-00:00:00
#SBATCH --array=0-85
#SBATCH --output=logs_rouse_b2/L8s95_%A_%a.out
set -a; source rouse_b2.env; STOP_FRAC=0.95; set +a
NRING=$((6144 + SLURM_ARRAY_TASK_ID * 256))
OUT=sweep_L800_s95_rouse_b2/nr${NRING}; mkdir -p $OUT
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src_stopfrac -t 8 src_stopfrac/SweepGelation.jl --L 800.0     --nlin_min 128 --nlin_max 641 --nlin_step 32 --nring_min $NRING --nring_max $((NRING + 1)) --nring_step 64     --trials 100 --k1 $K1 --k2 $K2 --alpha $ALPHA --nu $NU --beta $BETA --max_steps 10000000000 --resume --out_dir $OUT
