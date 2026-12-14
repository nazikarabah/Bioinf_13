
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

Differential gene-expression analysis was carried out in R using DESeq2 to compare the original (`Chassis_F`) and evolved (`E_Chassis_F`) yeast strains.

The analysis used six RNA-seq samples, with three biological replicates in each group.

### Analysis steps

1. Read the raw gene-count matrix and sample metadata.
2. Check that the sample IDs and conditions match.
3. Remove genes with zero counts across all samples.
4. Run DESeq2 with the original strain as the reference.
5. Identify differentially expressed genes using an adjusted p-value below 0.05.
6. Apply an additional absolute log2 fold-change threshold of at least 1 to identify twofold expression changes.
7. Generate PCA, volcano and sample-distance heatmap figures.
8. Validate the results and save the analysis outputs.

### Main results

- **5,448 genes** analysed after removing 3 genes with zero counts.
- **3,136 genes** with adjusted p-values below 0.05.
- **742 genes** meeting both the adjusted p-value and twofold-change thresholds.
- **420 genes upregulated** and **322 downregulated** in the evolved strain.
- PCA showed clear separation between the original and evolved samples, with PC1 explaining 93% of the variance and PC2 explaining 6%.
- Sample-distance analysis showed greater variability among evolved replicates.

### R scripts

The following files are available in the `scripts/` folder:

- `deseq2_fumarate.R` — DESeq2 differential expression analysis.
- `plot_pca.R` — PCA of the 500 most variable genes.
- `plot_volcano.R` — Volcano plot of differential expression results.
- `validate_fumarate.R` — Statistical validation and sample-distance calculations.
- `heatmap_with_legend.R` — Sample-distance heatmap with a colour legend.

### Figures

The final plots are saved in the `figures/` folder:

- `PCA_fumarate_final.png`
- `Volcano_fumarate_final.png`
- `Sample_distance_heatmap_final.png`

### Results and metadata

The `results/` folder contains:

- `DESeq2_fumarate_results.csv`
- `DESeq2_fumarate_summary.csv`
- `PCA_fumarate_coordinates.csv`
- `sample_distance_matrix.csv`
- `sample_distance_pairs.csv`
- `software_versions.txt`

The sample conditions used for DESeq2 are recorded in `metadata/real_sample_metadata.csv`.

### Running the analysis

The R scripts should be run in this order:

1. `deseq2_fumarate.R`
2. `plot_pca.R`
3. `plot_volcano.R`
4. `validate_fumarate.R`
5. `heatmap_with_legend.R`

The analysis was tested on King's CREATE HPC using R 4.5.1. The five scripts completed successfully, and the DESeq2 results were numerically consistent with the original analysis.

See [README_Hamnah.md](../main/README_Hamnah.md) for additional details.

---

## Scientific reproducibility and comparison with the published study — Nazik

### Comparison with the original study

*To be completed by Nazik.*

### Similarities and differences in the findings

*To be completed by Nazik.*

### Possible reasons for discrepancies

*To be completed by Nazik.*

### Reproducibility considerations

*To be completed by Nazik.*

---

## Scientific report

The group's scientific report is available in [report/scientific_report.md](report/scientific_report.md).

The report contains the Introduction, Methods, Results and Discussion, combining contributions from all three group members.
