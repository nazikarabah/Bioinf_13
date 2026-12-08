#!/bin/bash
set -euo pipefail
cd /scratch/grp/msc_appbio/RNAseq_Group13

samples=(ERR4553381 ERR4553382 ERR4553383 ERR4553389 ERR4553391)
sample="${samples[$SLURM_ARRAY_TASK_ID]}"
output="counts/batch/${sample}.counts.tsv"

"$HOME/group13-tools/bin/micromamba" run \
  -r "$HOME/group13-tools/mamba" -n htseq_205 \
  htseq-count -f bam -r pos -s reverse -t exon -i gene_id -m union \
  "alignment/$sample/Aligned.sortedByCoord.out.bam" \
  reference/CENPK113-7D.gtf > "$output.tmp"

mv "$output.tmp" "$output"
