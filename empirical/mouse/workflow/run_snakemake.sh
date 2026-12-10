#!/bin/bash
#SBATCH --job-name=deer_mouse_snakemake
#SBATCH --partition=compute
#SBATCH --account=guerrerolab_cpu
#SBATCH --time=4-00:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=/share/guerrerolab/baturne5/deer_mouse_gulf_islands/workflows/reseq/snakemake_controller_%j.log

set -euo pipefail

WORKFLOW_DIR=/share/guerrerolab/baturne5/deer_mouse_gulf_islands/workflows/reseq
SNAKEMAKE_ENV=${SNAKEMAKE_ENV:-/share/guerrerolab/baturne5/envs/deer-mouse-reseq-slurm}

export XDG_CACHE_HOME=/share/guerrerolab/baturne5/deer_mouse_gulf_islands/.cache
export TMPDIR=/share/guerrerolab/baturne5/tmp
export PATH="$SNAKEMAKE_ENV/bin:$PATH"

mkdir -p "$XDG_CACHE_HOME" "$TMPDIR"
cd "$WORKFLOW_DIR"

if [[ ! -x "$SNAKEMAKE_ENV/bin/snakemake" ]]; then
    echo "Missing workflow environment: $SNAKEMAKE_ENV" >&2
    echo "Create it from envs/reseq.yaml before submitting this controller." >&2
    exit 2
fi

exec "$SNAKEMAKE_ENV/bin/snakemake" --snakefile Snakefile "$@"
