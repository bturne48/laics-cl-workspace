#!/bin/bash
#SBATCH --job-name=ag1k_2la_stats
#SBATCH --time=02:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --output=slurm-%j.ag1k_2la_stats.out

set -euo pipefail
/share/guerrerolab/baturne5/envs/ag1k-allel/bin/python -I \
    /share/guerrerolab/baturne5/mosqLaics/ag1k_phase1_2la_empirical_stats.py "$@"
