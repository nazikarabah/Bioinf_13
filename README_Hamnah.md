# Person B: Differential Gene Expression Analysis

## Project
Reproduction of RNA-seq findings from Pereira et al. (2021),
comparing original and evolved fumarate-producing yeast.

## Contribution
Person B performed differential gene expression analysis using
DESeq2 in R, generated PCA and volcano plots, and assessed
sample-to-sample distances.

## Experimental groups
Original strain (Chassis_F):
ERR4553381, ERR4553382, ERR4553383

Evolved strain (E_Chassis_F):
ERR4553389, ERR4553390, ERR4553391

## Input data
- results/gene_counts.csv: Raw integer gene counts produced by Person A.
- metadata/real_sample_metadata.csv: Experimental groups.

## Analysis
1. Import gene counts and sample metadata.
2. Confirm sample identities and ordering.
3. Remove genes with zero counts in all samples.
4. Perform DESeq2 analysis using design ~ condition.
5. Compare E_Chassis_F against Chassis_F.
6. Generate PCA using variance-stabilised counts.
7. Generate a volcano plot.
8. Calculate sample-to-sample distances and generate heatmaps.

## Results
Genes analysed: 5,448
Genes with adjusted p-value < 0.05: 3,136

Genes meeting adjusted p-value < 0.05 and |log2FC| >= 1:
- Upregulated: 420
- Downregulated: 322
- Total: 742

PCA:
- PC1: 93% variance
- PC2: 6% variance

Mean Euclidean distances:
- Within original group: 11.86
- Within evolved group: 24.52
- Between groups: 53.95

## Scripts
- deseq2_fumarate.R: Differential expression analysis.
- plot_pca.R: Principal component analysis.
- plot_volcano.R: Volcano plot.
- validate_fumarate.R: Statistical and sample-distance checks.
- heatmap_with_legend.R: Labelled sample-distance heatmap.

## Reproducibility
Run scripts in the order listed above using R 4.5.1
with DESeq2 and ggplot2 installed.

The scripts were executed on King's CREATE HPC.
They currently use paths under ~/rnaseq-person-b/,
which must be adapted if running elsewhere.

See results/software_versions.txt for recorded package versions.

## Interpretation
The results demonstrate substantial transcriptomic differences
between original and evolved fumarate-producing yeast.

The evolved biological replicates show greater within-group
variation than the original replicates.

Comparison with the published study and functional interpretation
are being conducted separately by Person C.

These findings should not be interpreted as demonstrating
causal effects of particular genes on fumarate production.
