#!/bin/bash
#SBATCH --partition=xfer
#SBATCH --job-name=env_ag1k_allel
#SBATCH --time=02:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=slurm-%j.env_ag1k_allel.out

set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda create -y -p /share/guerrerolab/baturne5/envs/ag1k-allel \
    --override-channels -c conda-forge \
    python=3.11 scikit-allel h5py numpy pandas matplotlib
/share/guerrerolab/baturne5/envs/ag1k-allel/bin/python -I -c "import allel, h5py, numpy, pandas, matplotlib; print('allel', allel.__version__, 'h5py', h5py.__version__, 'numpy', numpy.__version__)"
