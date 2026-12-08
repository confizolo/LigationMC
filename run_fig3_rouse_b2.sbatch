#!/bin/bash
# Fig. 3 (b-d) and SI S1 MC data with the Rouse-merge rates with beta = 2 (rouse_b2.env): L = 80 reference systems, same seeds as the k2_0177 files.
#SBATCH --job-name=fig3b2
#SBATCH --partition=long
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs_rouse_b2/fig3_%A_%a.out
#SBATCH --array=0-2
set -a; source rouse_b2.env; set +a
J="/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=/storage/datastore-personal/s2469797/main/olympic_gels/6_LigMC/src -t 16"
cd ../paper_figures
case $SLURM_ARRAY_TASK_ID in
0) $J generate_mc_gel_curves_k2_0177.jl 80 ;;
1) $J generate_mc_valence_at_stage_k2_0177.jl 20 ;;
2) $J generate_mc_stage1_ring_sizes.jl $K2 si_data/mc_stage1_ring_sizes_rouse_b2.csv 20000 ;;
esac
