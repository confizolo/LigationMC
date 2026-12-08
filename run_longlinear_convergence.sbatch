#!/bin/bash
# Does the gelation stage converge with box size for long linears (giant-chain regime)?
# 4 systems from the L=800 extended map x L = 800, 1000, 1200; 40 trials; new clock + mass gelation.
#SBATCH --job-name=ll_conv
#SBATCH --partition=long
#SBATCH --array=0-11
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs_longlinear/ll_%A_%a.out
#SBATCH --error=logs_longlinear/ll_%A_%a.err
LS=(800 1000 1200)
NRINGS=(8000 8000 16000 16000)
NLINS=(320 640 320 640)
L=${LS[$((SLURM_ARRAY_TASK_ID / 4))]}
NRING=${NRINGS[$((SLURM_ARRAY_TASK_ID % 4))]}
NLIN=${NLINS[$((SLURM_ARRAY_TASK_ID % 4))]}
echo "L=$L N_ring=$NRING N_lin=$NLIN"; date
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 src/SweepGelation.jl \
    --L ${L}.0 --trials 40 \
    --nlin_min $NLIN --nlin_max $((NLIN + 1)) --nlin_step 16 \
    --nring_min $NRING --nring_max $((NRING + 1)) --nring_step 16 \
    --k1 1.0 --k2 0.177065 --alpha 0.5 --max_steps 1000000000000 \
    --out_dir sweep_longlinear/L${L}_nr${NRING}_nl${NLIN}
date
