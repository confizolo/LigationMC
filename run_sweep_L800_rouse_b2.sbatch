#!/bin/bash
# beta = 2 copy of run_sweep_L800_rouse.sbatch (rouse_b2.env), PRL draft 2026-10-29
# Fig 4a/4d (and S9a) map with the MD-calibrated melt rates (rouse_b2.env), run locally because Eddie scratch was purged and
# unresponsive on 2026-10-13. Same grid/seeds/options as run_sweep_L800_rouse_eddie.sh: N_ring 6144-28032 (step 64), one
# task per N_ring; N_lin 128-640 (step 16); 100 runs, 100 stages. One output folder per task (merge sweep_summary.csv after).
#SBATCH --job-name=L800rb2
#SBATCH --partition=long
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=3-00:00:00
#SBATCH --array=0-342
#SBATCH --output=logs_rouse_b2/L800_%A_%a.out
set -a; source rouse_b2.env; set +a
NRING=$((6144 + SLURM_ARRAY_TASK_ID * 64))
OUT=sweep_L800_rouse_b2/nr${NRING}; mkdir -p $OUT
date
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 src/SweepGelation.jl --L 800.0 \
    --nlin_min 128 --nlin_max 641 --nlin_step 16 --nring_min $NRING --nring_max $((NRING + 1)) --nring_step 64 \
    --trials 100 --k1 $K1 --k2 $K2 --alpha $ALPHA --nu $NU --beta $BETA --max_steps 10000000000 --resume --out_dir $OUT
date
