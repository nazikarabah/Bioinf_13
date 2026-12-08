#!/bin/bash
set -euo pipefail

cd /scratch/grp/msc_appbio/RNAseq_Group13
samples=(ERR4553381 ERR4553382 ERR4553383 ERR4553389 ERR4553391)
sample="${samples[$SLURM_ARRAY_TASK_ID]}"
fastq="preprocess/batch/$sample/faqcs/QC.unpaired.trimmed.fastq"

test -s "$fastq"
mkdir -p "alignment/$sample"

singularity exec --bind "$PWD:/work" \
  /scratch/grp/msc_appbio/containersPipelines/star-alignment_latest.sif STAR \
  --runThreadN "$SLURM_CPUS_PER_TASK" \
  --genomeDir /work/reference/star_index \
  --readFilesIn "/work/$fastq" \
  --outSAMtype BAM SortedByCoordinate \
  --limitBAMsortRAM 2000000000 \
  --outFileNamePrefix "/work/alignment/$sample/"
