#!/bin/bash
#SBATCH --partition=xfer
#SBATCH --job-name=ag1k_p1_2L
#SBATCH --time=02:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G

set -euo pipefail

OUTDIR=/share/guerrerolab/baturne5/ag1000g_phase1_ar3
BASE_URL=https://ngs.sanger.ac.uk/production/ag1000g/phase1/AR3

mkdir -p "$OUTDIR"
cd "$OUTDIR"

curl -fL \
    --retry 10 \
    --retry-all-errors \
    --continue-at - \
    --output ag1000g.phase1.ar3.haplotypes.2L.h5 \
    "$BASE_URL/haplotypes/main/hdf5/ag1000g.phase1.ar3.haplotypes.2L.h5"

curl -fL \
    --retry 10 \
    --retry-all-errors \
    --continue-at - \
    --output samples.meta.txt \
    "$BASE_URL/samples/samples.meta.txt"

curl -fL \
    --retry 10 \
    --retry-all-errors \
    --continue-at - \
    --output samples.karyotype.txt \
    "$BASE_URL/samples/samples.karyotype.txt"

curl -fL \
    --retry 10 \
    --retry-all-errors \
    --continue-at - \
    --output AgamP3.accessible.fa \
    "$BASE_URL/accessibility/Anopheles-gambiae-PEST_CHROMOSOMES_AgamP3.accessible.fa"

printf '%s  %s\n' \
    21eec7b9de718cbec11eebe394374726 ag1000g.phase1.ar3.haplotypes.2L.h5 \
    d9e6fcb35faa1b1a03331fd67774d7ae samples.meta.txt \
    e3905e28baf658a103327a6c04b7c384 samples.karyotype.txt \
    28d7d592f1fba1ade7a568b3056b89ed AgamP3.accessible.fa |
    md5sum -c -