#!/bin/bash
#SBATCH --job-name=fitstg
#SBATCH --partition=long
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs_rouse/fitstage_%j.out
python3 -u vis/fit_rates_by_stage.py
