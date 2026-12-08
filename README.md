# Bioinf_13

## RNA-seq preprocessing and gene counting

This workflow uses six single-end RNA-seq samples from E-MTAB-9499.
The comparison is between the original fumarate-producing yeast strain
(`Chassis_F`) and the evolved strain (`E_Chassis_F`), with three biological
replicates per group.

## Workflow

1. Assess raw read quality with FastQC.
2. Trim adapters with Cutadapt, then perform quality trimming with FaQCs.
3. Assess the trimmed reads with FastQC.
4. Align the trimmed reads to the yeast reference genome with STAR.
5. Count reads per gene with HTSeq-count using reverse strandedness (`-s reverse`).
6. Combine the six count files into one raw gene-count matrix.

Sample `ERR4553390` was processed separately as a pilot. The other five
samples were processed in batch. See the [workflow commands](scripts/run_commands.md)
for the pilot commands and counting settings.

## Reference and software

STAR used the *Saccharomyces cerevisiae* CEN.PK113-7D reference assembly
`GCA_000269885.1`. The FASTA and GTF used in this workflow came from NCBI.
The original study used Ensembl Fungi annotation for the same assembly.

Recorded software versions include FastQC 0.12.1, Cutadapt 4.7,
FaQCs 2.08, STAR 2.6.1d, and HTSeq 2.0.5.
STAR was run in a Singularity container.

## Files for downstream analysis

- [Sample metadata](metadata/samples.tsv) lists the samples and their groups.
- [Gene-count matrix](results/gene_counts.csv) contains raw integer counts for DESeq2.
- [STAR alignment summary](results/alignment_summary.tsv) reports mapping statistics.
- [Quality control records](qc/) include FastQC summaries, trimming results
  and file integrity checks.