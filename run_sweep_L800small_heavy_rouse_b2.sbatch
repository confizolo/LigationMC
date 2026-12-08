#!/bin/bash
# SI S5.2: the L = 80 parameter window (N_lin 16-160, N_ring 256-1040) at L = 800, 100 runs (beta = 2).
# beta = 2 copy of run_sweep_small_maps_rouse.sbatch (rouse_b2.env), PRL draft 2026-10-29
# SI S9b/S13 maps with the Rouse-merge rates, run locally (originals: Eddie run_sweep_L80_grid_eddie.sh, 1000 trials, and
# run_sweep_L200_grid80_eddie.sh, 100 trials). Tasks 0-489: L = 80; 490-979: L = 200. One folder per task.
#SBATCH --job-name=map8sb2h
#SBATCH --partition=long
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs_rouse_b2/maps800_%A_%a.out
#SBATCH --array=0-489
set -a; source rouse_b2.env; set +a
I=$((SLURM_ARRAY_TASK_ID % 490))
L=800; TR=${TR:-20}   # heavy cells (N_lin <= 64): 20 runs
NLIN=$((16 + (I % 10) * 16)); NRING=$((256 + (I / 10) * 16))
OUT=sweep_L800small_rouse_b2/nr${NRING}_nl${NLIN}; mkdir -p $OUT
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 src/SweepGelation.jl --L ${L}.0 --trials $TR \
    --nlin_min $NLIN --nlin_max $((NLIN + 1)) --nlin_step 16 --nring_min $NRING --nring_max $((NRING + 1)) --nring_step 16 \
    --k1 $K1 --k2 $K2 --alpha $ALPHA --nu $NU --beta $BETA --max_steps 10000000000 --resume --out_dir $OUT
