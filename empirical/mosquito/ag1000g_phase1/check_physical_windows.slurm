#!/bin/bash
#SBATCH --job-name=check_physwin
#SBATCH --time=02:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --output=slurm-%j.check_physwin.out

set -euo pipefail
/share/guerrerolab/baturne5/envs/ag1k-allel/bin/python -I \
    /share/guerrerolab/baturne5/mosqLaics/check_physical_windows.py 
