#!/bin/bash
#SBATCH --partition=xfer
#SBATCH --job-name=ag3_2la_census
#SBATCH --time=1-00:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G


set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /share/guerrerolab/baturne5/malariagen

export CLOUDSDK_CONFIG=/share/guerrerolab/baturne5/google-cloud-config-gmail
export GOOGLE_APPLICATION_CREDENTIALS="$CLOUDSDK_CONFIG/application_default_credentials.json"

python -u /usr/local/usrapps/guerrerolab/baturne5/ag3_2la_census.py \
    --out /share/guerrerolab/baturne5/ag3_2la_census \
    --min-per-cell 10
