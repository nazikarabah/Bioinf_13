# Bioinf_13

## RNA-seq preprocessing and gene counting

This workflow uses six single-end RNA-seq samples from E-MTAB-9499. The comparison is between the original fumarate-producing yeast strain (`Chassis_F`) and the evolved strain (`E_Chassis_F`), with three biological replicates per group.

## Workflow

1. Assess raw read quality with FastQC.
2. Trim adapters with Cutadapt, then perform quality trimming with FaQCs.
3. Assess the trimmed reads with FastQC.
4. Align the trimmed reads to the yeast reference genome with STAR.
5. Count reads per gene with HTSeq-count using reverse strandedness (`-s reverse`).
6. Combine the six count files into one raw gene-count matrix.

Sample `ERR4553390` was processed separately as a pilot. The other five samples were processed in batch. See the [workflow commands](https://github.com/nazikarabah/Bioinf_13/blob/main/scripts/run_commands.md) for the pilot commands and counting settings.

## Reference and software

STAR used the *Saccharomyces cerevisiae* CEN.PK113-7D reference assembly `GCA_000269885.1`. The FASTA and GTF used in this workflow came from NCBI. The original study used Ensembl Fungi annotation for the same assembly.



Recorded software versions include FastQC 0.12.1, Cutadapt 4.7, FaQCs 2.08, STAR 2.6.1d, and HTSeq 2.0.5. STAR was run in a Singularity container.

## Files for downstream analysis

- [Sample metadata](https://github.com/nazikarabah/Bioinf_13/blob/main/metadata/samples.tsv) lists the samples and their groups.
- [Gene-count matrix](https://github.com/nazikarabah/Bioinf_13/blob/main/results/gene_counts.csv) contains raw integer counts for DESeq2.
- [STAR alignment summary](https://github.com/nazikarabah/Bioinf_13/blob/main/results/alignment_summary.tsv) reports mapping statistics.
- [Quality control records](https://github.com/nazikarabah/Bioinf_13/blob/main/qc) include FastQC summaries, trimming results and file integrity checks.

---

## Differential gene-expression analysis — Hamnah

### Overview

I used DESeq2 in R to compare gene expression between the original (`Chassis_F`) and evolved (`E_Chassis_F`) yeast strains, using three biological replicates per group.

### Analysis

1. Loaded the raw gene-count matrix and sample metadata, checking that all six sample IDs matched.
2. Removed genes with zero counts across all samples.
3. Ran DESeq2 with `Chassis_F` as the reference condition.
4. Used Benjamini–Hochberg-adjusted p-values below 0.05 to identify statistically significant genes.
5. Applied an additional absolute log2 fold-change threshold of at least 1 to identify genes with twofold expression differences.
6. Generated PCA, volcano and sample-distance heatmap plots, and checked the results against the initial analysis.

### Main results

- 5,448 genes were analysed after excluding three genes with zero counts.
- 3,136 genes had an adjusted p-value below 0.05.
- 742 genes met both the significance and twofold-change thresholds: 420 upregulated and 322 downregulated in evolved yeast.
- The PCA separated the original and evolved samples, with PC1 explaining 93% of the variance and PC2 explaining 6%.
- Sample-distance analysis showed greater variation between evolved replicates than between original replicates.

### Scripts and files

The scripts in `scripts/` are:

- `deseq2_fumarate.R` — DESeq2 differential-expression analysis and summary table.
- `plot_pca.R` — PCA of the 500 most variable genes.
- `plot_volcano.R` — Volcano plot of differential-expression results.
- `validate_fumarate.R` — Results validation and sample-distance calculations.
- `heatmap_with_legend.R` — Sample-distance heatmap with colour legend.

The three final plots are in `figures/`:

- `PCA_fumarate_final.png`
- `Volcano_fumarate_final.png`
- `Sample_distance_heatmap_final.png`

Outputs are in `results/`, including `DESeq2_fumarate_results.csv`, `DESeq2_fumarate_summary.csv`, `PCA_fumarate_coordinates.csv`, `sample_distance_matrix.csv`, `sample_distance_pairs.csv`, and `software_versions.txt`. The DESeq2 group assignments are in `metadata/real_sample_metadata.csv`.

### Running the analysis

The R scripts were run on King's CREATE HPC with R 4.5.1. Run them in this order:

1. `deseq2_fumarate.R`
2. `plot_pca.R`
3. `plot_volcano.R`
4. `validate_fumarate.R`
5. `heatmap_with_legend.R`

The five scripts completed successfully in a separate test project. DESeq2 output values were numerically equivalent to the earlier results, and the genes' up/down/other classifications were unchanged.

**Note:** The scripts use `RNASEQ_PROJECT_DIR` (defaulting to `~/rnaseq-person-b`) to locate most project files. The heatmap script contains paths specific to the CREATE directory and should be adjusted when running the workflow elsewhere.

More detail is available in [README_Hamnah.md](README_Hamnah.md).

---

## Scientific reproducibility and published-study comparison — Nazik

### Comparison with the original study

*To be completed by Nazik.*

### Similarities and differences in findings

*To be completed by Nazik.*

### Possible reasons for discrepancies

*To be completed by Nazik.*

### Reproducibility considerations

*To be completed by Nazik.*

---

## Scientific report

The shared report is in [report/scientific_report.md](report/scientific_report.md).
