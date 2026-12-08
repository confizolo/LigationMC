#!/bin/bash
# beta = 2 copy of run_sweep_small_maps_rouse.sbatch (rouse_b2.env), PRL draft 2026-10-29
# SI S9b/S13 maps with the Rouse-merge rates, run locally (originals: Eddie run_sweep_L80_grid_eddie.sh, 1000 trials, and
# run_sweep_L200_grid80_eddie.sh, 100 trials). Tasks 0-489: L = 80; 490-979: L = 200. One folder per task.
#SBATCH --job-name=mapsrb2
#SBATCH --partition=long
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs_rouse_b2/maps_%A_%a.out
#SBATCH --array=0-979
set -a; source rouse_b2.env; set +a
I=$((SLURM_ARRAY_TASK_ID % 490))
if [ $SLURM_ARRAY_TASK_ID -lt 490 ]; then L=80; TR=1000; else L=200; TR=100; fi
NLIN=$((16 + (I % 10) * 16)); NRING=$((256 + (I / 10) * 16))
OUT=sweep_L${L}_rouse_b2/nr${NRING}_nl${NLIN}; mkdir -p $OUT
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 src/SweepGelation.jl --L ${L}.0 --trials $TR \
    --nlin_min $NLIN --nlin_max $((NLIN + 1)) --nlin_step 16 --nring_min $NRING --nring_max $((NRING + 1)) --nring_step 16 \
    --k1 $K1 --k2 $K2 --alpha $ALPHA --nu $NU --beta $BETA --max_steps 10000000000 --resume --out_dir $OUT
