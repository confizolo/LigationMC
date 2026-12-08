#!/bin/sh
#$ -N L80_a05
#$ -cwd
#$ -l h_rt=04:00:00
#$ -l h_vmem=4G
#$ -pe sharedmem 8
#$ -t 1-16
#$ -o /exports/eddie/scratch/s2469797/6_LigMC/logs_L80/
#$ -e /exports/eddie/scratch/s2469797/6_LigMC/logs_L80/

. /etc/profile.d/modules.sh
module load julia/1.10.4

cd /exports/eddie/scratch/s2469797/6_LigMC

echo "=== Starting L=80 (alpha=0.5) Reference Sweep Task $SGE_TASK_ID ==="
date

julia -t 8 run_sweep_L80_reference_alpha05.jl sweep_L80_alpha05 $SGE_TASK_ID

echo "=== Finished Task $SGE_TASK_ID ==="
date
