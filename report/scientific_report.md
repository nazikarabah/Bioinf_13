# Scientific Report

## 1. Introduction
Nazik

## 2. Methods

### 2.1 RNA-seq preprocessing and alignment

We obtained six single-end RNA-seq samples from the ArrayExpress dataset E-MTAB-9499. All preprocessing and alignment steps were performed on the King’s College London CREATE high-performance computing cluster.

Firstly, we assessed the quality of the raw sequencing reads using FastQC (v0.12.1). Cutadapt (v4.7) was used to remove adapter sequences, followed by quality filtering with FaQCs (v2.08). We applied a quality threshold of 20 and a minimum read length of 30 bp. Then we repeated FastQC to evaluate changes in sequencing quality after trimming.

The reference genome and corresponding gene annotation of Saccharomyces cerevisiae CEN.PK113-7D (GCA_000269885.1) were obtained from NCBI. We aligned the filtered reads to the reference genome using STAR (v2.6.1d) and saved the alignment results as coordinate-sorted BAM files.

Gene-level counts were generated using HTSeq-count (v2.0.5) in union mode with reverse-stranded counting to match the first-strand library preparation. HTSeq-count assigned reads to exons and grouped them by gene ID. Finally, we combined the raw integer counts into a single matrix for subsequent DESeq2 analysis.

### 2.2 Differential gene-expression analysis

Raw gene counts from six RNA-seq samples were analysed using DESeq2 in R (version 4.5.1). Three biological replicates of the original yeast strain (*Chassis_F*) were compared with three replicates of the evolved strain (*E_Chassis_F*). Sample metadata were matched to the count matrix, and genes with zero counts across all samples were removed.

Differential gene expression was assessed using DESeq2, which models count data using a negative binomial distribution. The original strain was used as the reference group. DESeq2 performed normalisation and dispersion estimation, and p-values were adjusted using the Benjamini–Hochberg method. Genes were considered statistically significant at an adjusted p-value below 0.05, while an absolute log2 fold change of at least 1 was used to identify twofold expression differences.

Variance-stabilised counts were used for principal component analysis (PCA) of the 500 most variable genes. Euclidean distances between samples were calculated to assess replicate similarity. Results were visualised using PCA, volcano and sample-distance heatmap plots.

## 3. Results

### 3.1 Sequencing and alignment results

All six samples passed the FastQC per-base sequence quality and adapter content checks before and after trimming. However, FastQC identified high sequence duplication levels in all samples. Three samples contained overrepresented sequences, and one sample (ERR4553390) also showed a GC content warning. These warnings remained after trimming.

Cutadapt detected adapter sequences in 2.7–3.6% of reads. FaQCs discarded only 915 of the 216,122,174 original reads, retaining more than 99.99% of reads across all six samples. The final read lengths ranged from 30 to 85 bp.

STAR achieved unique alignment rates of 95.49%–96.86%, while 1.06–1.22% of reads mapped to multiple locations. HTSeq-count assigned about 24.25–33.54 million reads per sample to genes. The final count matrix contained 5,451 genes across six samples.

### 3.2 Differential gene expression

Following the removal of three genes with zero counts, 5,448 genes were analysed. DESeq2 identified 3,136 differentially expressed genes (adjusted p < 0.05). Of these, 742 also showed an absolute log2 fold change ≥1, comprising 420 upregulated and 322 downregulated genes in the evolved yeast strain (Figure 2).

Principal component analysis (PCA) showed clear separation between the original and evolved strains along PC1, which explained 93% of the total variance, while PC2 accounted for 6% (Figure 1). The original replicates clustered closely together, whereas the evolved replicates showed greater variability.

Sample-distance analysis supported this pattern, with mean within-group Euclidean distances of 11.86 for the original strain and 24.52 for the evolved strain, compared with 53.95 between strains (Figure 3). These findings indicate substantial differences in gene expression between the two strains, alongside greater variability among the evolved replicates.

## 4. Discussion
Nazik

## 5. References
