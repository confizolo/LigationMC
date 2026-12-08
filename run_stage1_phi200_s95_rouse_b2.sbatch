#!/bin/bash
# SI S8: stage-1 f1 and phi_C with stages stopped at 95% of the linear-polymer mass cyclised (beta = 2): the dumped
# stage-1 cyclised rings (sweep_stage1_cycles200_rouse_b2, closure order) truncated by vis/truncate_cycles.py, then the
# usual linking scan over N_ring (same grid as run_stage1_phi200_rouse_b2.sbatch).
#SBATCH --job-name=s95phib2
#SBATCH --partition=long
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --array=0-60
#SBATCH --time=2-00:00:00
#SBATCH --output=logs_rouse_b2/s95p_%A_%a.out
set -a; source rouse_b2.env; set +a
mkdir -p sweep_stage1_cycles200_rouse_b2_s95 sweep_stage1_phi200_rouse_b2_s95
NL=$((64 + 16 * SLURM_ARRAY_TASK_ID))
python3 vis/truncate_cycles.py sweep_stage1_cycles200_rouse_b2/nlin${NL}.csv sweep_stage1_cycles200_rouse_b2_s95/nlin${NL}.csv 0.95
/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8 vis/stage1_phi_scan.jl 800 5.0 0.05 sweep_stage1_cycles200_rouse_b2_s95/nlin${NL}.csv 1024:128:49152     sweep_stage1_phi200_rouse_b2_s95/nlin${NL}.csv
