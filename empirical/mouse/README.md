# Gulf Islands deer-mouse resequencing

Reproducible staging and Snakemake analysis for NCBI BioProject
`PRJNA1337437` (Howell et al. 2025, *Molecular Biology and Evolution*,
doi:10.1093/molbev/msaf254).

The archive contains 83 paired-end WGS libraries representing 79 wild-caught
*Peromyscus maniculatus* plus four independently prepared technical-replicate
libraries. The biological samples comprise 32 Maple Ridge mainland mice, 31
Saturna Island mice, and 16 Pender Island mice.

## Layout

- `metadata/`: frozen public ENA/NCBI metadata and generated audit tables.
- `data/reseq/`: accession lists, transfer scripts, and downloaded FASTQs.
- `data/reference/`: expected location of HU_Pman_2.1.3.
- `workflows/reseq/`: Snakemake workflow and Slurm profile.
- `analysis/reseq_snakemake/`: workflow outputs.

No sequence data are downloaded automatically. First download the reference
and FASTQs using the xfer scripts, then validate inputs before launching the
computational targets.

The preprocessing commands and versions follow the authors' pinned
`sequence_processing` recipe: BBMap/BBDuk 38.96, Trimmomatic 0.39, BWA-MEM
0.7.17, and Picard/GATK 4.2.0.0. The adapter FASTA is copied from commit
`eaecffed44d0db032eb8398e707022e47427405e` of their repository. Calling and
site filtering follow its `variant_calling` recipe.

The public ENA files are consolidated into one paired FASTQ per archived
library. The paper instead began with 17--18 original lane pairs per mouse and
assigned a read group per lane. This workflow therefore uses one valid read
group per SRA library; it preserves the reads but cannot reconstruct exact
lane-level provenance from the consolidated files.

```bash
cd /share/guerrerolab/baturne5/deer_mouse_gulf_islands

# These only stage data; inspect them before submission. Together the FASTQs
# require about 2.7 TB compressed, plus working/output space.
sbatch data/reference/download_reference.slurm
sbatch data/reseq/download_ena_fastq_array.slurm
sbatch data/reseq/download_sra_fallback_array.slurm

cd /share/guerrerolab/baturne5/deer_mouse_gulf_islands/workflows/reseq

# Metadata-only validation works before any downloads.
./run_snakemake.sh -n metadata_check

# Once reference and FASTQs exist:
./run_snakemake.sh --profile profiles/slurm input_check
./run_snakemake.sh --profile profiles/slurm pilot
./run_snakemake.sh --profile profiles/slurm align_all
./run_snakemake.sh --profile profiles/slurm gvcf_all
./run_snakemake.sh --profile profiles/slurm joint_call_all
```

`joint_call_all` reproduces the paper's population-specific, per-chromosome
GATK calling and basic site filters. The more specialized private-site rescue,
relatedness filtering, repeat/gene masks, and demographic-inference branch are
deliberately downstream stages; they should be added only after the raw calls
and technical-replicate concordance have been audited.
