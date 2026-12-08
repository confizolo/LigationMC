#!/bin/bash
# beta = 2 copy of run_row_plus10_rouse.sbatch (rouse_b2.env), PRL draft 2026-10-29
# Fig. 4d: gel mass fraction and elapsed time up to gelation + 10 along the top row of the map, L = 800.
# Rouse-merge rates: the top row is N_ring = 28,032 (stage-1 boundary minimum ~19,500); 12 stages in case of stage-2 gelation.
# The row gels at stage 1, so 11 stages cover gelation .. +10. 33 N_lin, 200 trials each.
#SBATCH --job-name=row10rb2
#SBATCH --partition=long
#SBATCH --array=0-32
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs_rouse_b2/r10_%A_%a.out
#SBATCH --error=logs_rouse_b2/r10_%A_%a.err
set -a; source rouse_b2.env; set +a   # Rouse-merge rates (see rouse_b2.env)
mkdir -p sweep_row_plus10_rouse_b2
NL=$((128 + SLURM_ARRAY_TASK_ID * 16))
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 16 src/SweepGelation.jl \
    --L 800.0 --trials 200 --n_stages 12 \
    --nlin_min $NL --nlin_max $((NL + 1)) --nlin_step 16 \
    --nring_min 28032 --nring_max 28033 --nring_step 16 \
    --k1 1.0 --k2 $K2 --alpha $ALPHA --nu $NU --beta $BETA --max_steps 1000000000000 \
    --out_dir sweep_row_plus10_rouse_b2/L800_nl${NL}
