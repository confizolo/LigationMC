#!/bin/bash
# beta = 2 copy of run_convergence_diagonal_rouse.sbatch (rouse_b2.env), PRL draft 2026-10-29
# Box-size convergence of the gelation stage (Figure 4a): the four anti-diagonal systems
# (N_ring, N_lin) = (1024,64) (768,96) (512,128) (256,160) at L = 120 ... 1000, 100 trials each,
# Rouse-merge rates (rouse_b2.env), mass-based gelation recorded (src/ as of 2026-10-07). L = 80 and 400 come from the sweeps.
# One output folder per task, so no two tasks append to the same sweep_summary.csv.
#SBATCH --job-name=conv_diagrb2
#SBATCH --partition=long
#SBATCH --array=0-27
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs_rouse_b2/conv_%A_%a.out
#SBATCH --error=logs_rouse_b2/conv_%A_%a.err
set -a; source rouse_b2.env; set +a   # Rouse-merge rates (see rouse_b2.env)
mkdir -p sweep_convergence_rouse_b2

LS=(120 160 200 300 600 800 1000)
NRINGS=(1024 768 512 256)
NLINS=(64 96 128 160)

L=${LS[$((SLURM_ARRAY_TASK_ID / 4))]}
NRING=${NRINGS[$((SLURM_ARRAY_TASK_ID % 4))]}
NLIN=${NLINS[$((SLURM_ARRAY_TASK_ID % 4))]}
OUT=sweep_convergence_rouse_b2/L${L}_nr${NRING}_nl${NLIN}

echo "Task $SLURM_ARRAY_TASK_ID: L=$L N_ring=$NRING N_lin=$NLIN -> $OUT"
date

/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 src/SweepGelation.jl \
    --L ${L}.0 \
    --trials 100 \
    --nlin_min $NLIN --nlin_max $((NLIN + 1)) --nlin_step 16 \
    --nring_min $NRING --nring_max $((NRING + 1)) --nring_step 16 \
    --k1 1.0 --k2 $K2 --alpha $ALPHA --nu $NU --beta $BETA \
    --max_steps 10000000000 \
    --resume \
    --out_dir $OUT

echo "Finished task $SLURM_ARRAY_TASK_ID"
date
