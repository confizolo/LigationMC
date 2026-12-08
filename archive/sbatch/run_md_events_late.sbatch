#!/bin/bash
# MD ligation events of stages 1-50 (full replicas), read-only on cmstore -> md_rates/md_events_stages1-50.csv
#SBATCH --job-name=mdev
#SBATCH --partition=long
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs_rouse/mdevents_%j.out
python3 vis/md_event_rates.py 16 1-50
