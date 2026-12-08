#!/bin/bash -l
#SBATCH --job-name=group13_fastqc
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=fastqc_%j.log

set -e
cd /scratch/grp/msc_appbio/RNAseq_Group13
module load fastqc/0.12.1
fastqc --version
mkdir -p qc/fastqc_raw

fastqc --threads "$SLURM_CPUS_PER_TASK" --outdir qc/fastqc_raw \
    raw_fastq/ERR4553381.fastq.gz \
    raw_fastq/ERR4553382.fastq.gz \
    raw_fastq/ERR4553383.fastq.gz \
    raw_fastq/ERR4553389.fastq.gz \
    raw_fastq/ERR4553390.fastq.gz \
    raw_fastq/ERR4553391.fastq.gz
