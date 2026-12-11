#!/bin/bash
#SBATCH --job-name=diag_ug34
#SBATCH --time=02:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --output=slurm-%j.diag_ug34.out

set -euo pipefail
/share/guerrerolab/baturne5/envs/ag1k-allel/bin/python -I \
    /share/guerrerolab/baturne5/mosqLaics/diag_uganda_34mb.py 
