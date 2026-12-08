#!/bin/bash
# Fig. 4c inset: stage-1 cycles and phi_C at L = 80 (2000 runs) for the four MD N_lin, Rouse-merge rates
# (original: sweep_stage1_L80, same commands with default rates).
#SBATCH --job-name=s1L80r
#SBATCH --partition=long
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs_rouse/L80law_%j.out
set -a; source rouse.env; set +a
J="/home/s2469797/.julia-install/julia-1.10.4/bin/julia --project=src -t 8"
mkdir -p sweep_stage1_L80_rouse
for NL in 64 96 128 160; do
  $J vis/stage1_dump_cycles.jl 80 5.0 0.05 2000 $NL:16:$NL sweep_stage1_L80_rouse/cycles_nlin${NL}.csv
  $J vis/stage1_phi_scan.jl 80 5.0 0.05 sweep_stage1_L80_rouse/cycles_nlin${NL}.csv 256:256:1024 sweep_stage1_L80_rouse/phi_nlin${NL}.csv
done
