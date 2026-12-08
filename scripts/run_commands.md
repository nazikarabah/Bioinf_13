# Group 13 RNA-seq workflow commands

## 1. Raw FastQC
See [fastqc_group13.sh](fastqc_group13.sh).

## 2. Pilot preprocessing for ERR4553390

### Cutadapt

Run from the CREATE project directory. The pilot used Cutadapt 4.7.

```bash
cutadapt -j 2 \
  -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
  -o preprocess/pilot/ERR4553390.cutadapt.fastq.gz \
  raw_fastq/ERR4553390.fastq.gz
```

Cutadapt found an adapter in 1,250,478 reads (3.4%) and wrote all
36,249,280 reads to the output FASTQ.

### FaQCs

```bash
mkdir -p preprocess/pilot/faqcs_ERR4553390
"$HOME/group13-tools/bin/micromamba" run \
  -r "$HOME/group13-tools/mamba" -n faqcs_208 \
  FaQCs -t 2 -q 20 --min_L 30 -n 3 \
  -u preprocess/pilot/ERR4553390.cutadapt.fastq.gz \
  -d preprocess/pilot/faqcs_ERR4553390 \
  > preprocess/pilot/ERR4553390.faqcs.log 2>&1
```

FaQCs processed 36,249,280 reads from the Cutadapt output and
retained 36,249,139 reads. It discarded 141 reads: 138 were shorter
than 30 bp and 3 were removed by the low-complexity filter (0.9).
Quality trimming at Q20 affected 84,578 reads (0.23%).

The FaQCs log reports BWA extension trimming and an R error caused
by a missing `libgfortran.so.3` library. The trimmed FASTQ was used
for the subsequent FastQC run. 

### FastQC after trimming

Run from the CREATE project directory.

```bash
mkdir -p preprocess/pilot/fastqc_after

sbatch -p cpu --cpus-per-task=1 --mem=4G --time=01:00:00 \
  --job-name=g13_fastqc_after \
  --output=preprocess/pilot/fastqc_after/fastqc_%j.log \
  --wrap="bash -lc 'module load fastqc/0.12.1 && fastqc -t 1 -o preprocess/pilot/fastqc_after preprocess/pilot/faqcs_ERR4553390/QC.unpaired.trimmed.fastq'"
```

## 3. STAR genome indexing and pilot alignment

### Reference files

The genome FASTA and gene annotation GTF were downloaded from NCBI for
the *Saccharomyces cerevisiae* CEN.PK113-7D assembly `GCA_000269885.1`.

The following command was run from the CREATE project directory:

```bash
reference/tools/datasets download genome accession GCA_000269885.1 \
  --include genome,gtf,gff3 \
  --filename reference/CENPK113-7D_ncbi.zip
```

The files used to build the STAR index were:

- Genome FASTA: `reference/CENPK113-7D.fa`
- Gene annotation GTF: `reference/CENPK113-7D.gtf`


### STAR genome indexing

Run from the CREATE project directory. STAR built the index from the
CEN.PK113-7D reference FASTA and GTF. The pilot and batch alignments
used the index in `reference/star_index/`.

```bash
cd /scratch/grp/msc_appbio/RNAseq_Group13
mkdir -p reference/star_index alignment/logs

export STAR_SIF=/scratch/grp/msc_appbio/containersPipelines/star-alignment_latest.sif

sbatch -p cpu -c 4 --mem=8G -t 01:00:00 \
  -J g13_star_index \
  -o alignment/logs/index_%j.log \
  --wrap='singularity exec --bind "$PWD:/work" "$STAR_SIF" STAR \
  --runThreadN 4 --runMode genomeGenerate \
  --genomeDir /work/reference/star_index \
  --genomeFastaFiles /work/reference/CENPK113-7D.fa \
  --sjdbGTFfile /work/reference/CENPK113-7D.gtf \
  --sjdbOverhang 84 --genomeSAindexNbases 10 \
  --outFileNamePrefix /work/reference/star_index/'
```

### STAR pilot alignment retry for ERR4553390

Run from the CREATE project directory. This job used the existing STAR
index and the trimmed FASTQ from the FaQCs pilot run.

```bash
mkdir -p alignment/ERR4553390_retry alignment/logs

sbatch -p cpu -c 4 --mem=16G -t 02:00:00 \
  -J g13_star_pilot_retry \
  -o alignment/logs/star_pilot_retry_%j.log \
  --wrap='singularity exec --bind "$PWD:/work" \
  /scratch/grp/msc_appbio/containersPipelines/star-alignment_latest.sif STAR \
  --runThreadN 4 --genomeDir /work/reference/star_index \
  --readFilesIn /work/preprocess/pilot/faqcs_ERR4553390/QC.unpaired.trimmed.fastq \
  --outSAMtype BAM SortedByCoordinate --limitBAMsortRAM 2000000000 \
  --outFileNamePrefix /work/alignment/ERR4553390_retry/'
```

The coordinate-sorted BAM was written to
`alignment/ERR4553390_retry/Aligned.sortedByCoord.out.bam`.

## 4. HTSeq-count for ERR4553390

Run from the CREATE project directory. The pilot counting job used
HTSeq 2.0.5 and the coordinate-sorted BAM from the STAR retry.
The `-s reverse` setting was used for the first-strand library.
HTSeq counted exon overlaps by `gene_id` using union mode.

```bash
mkdir -p counts/pilot

sbatch -p cpu -c 1 --mem=8G -t 02:00:00 \
  -J g13_htseq_pilot \
  -o counts/pilot/htseq_%j.log \
  --wrap='"$HOME/group13-tools/bin/micromamba" run \
  -r "$HOME/group13-tools/mamba" -n htseq_205 \
  htseq-count -f bam -r pos -s reverse -t exon -i gene_id -m union \
  alignment/ERR4553390_retry/Aligned.sortedByCoord.out.bam \
  reference/CENPK113-7D.gtf > counts/pilot/ERR4553390.counts.tsv'
```

The output was `counts/pilot/ERR4553390.counts.tsv`.
For the other five samples, see [htseq_remaining.sh](htseq_remaining.sh).

## 5. Merge the six sample count files

Use [merge_counts.py](merge_counts.py) after HTSeq-count has finished
for all six samples. The script reads `ERR4553390` from `counts/pilot/`
and the other five samples from `counts/batch/`. It excludes HTSeq
summary rows beginning with `__` and checks that all samples contain
the same gene IDs and valid integer counts.

With the script available under `scripts/`, run from the CREATE project
directory containing `counts/`:

```bash
mkdir -p results
python3 scripts/merge_counts.py
```

The output is `results/gene_counts.csv`, with one row per gene and
one column of raw integer counts per sample.