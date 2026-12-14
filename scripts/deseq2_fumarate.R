
#!/usr/bin/env Rscript

# DESeq2 analysis of original and evolved fumarate-producing yeast
# Run using: Rscript scripts/deseq2_fumarate.R

# Load DESeq2 from my R library on CREATE
my_lib <- path.expand("~/R/library-4.5")
if (dir.exists(my_lib)) {
  .libPaths(c(my_lib, .libPaths()))
}

suppressPackageStartupMessages(library(DESeq2))

# Set the project folder
project_dir <- path.expand(
  Sys.getenv("RNASEQ_PROJECT_DIR", "~/rnaseq-person-b")
)

# Find the input files
count_file <- file.path(project_dir, "data/gene_counts.csv")
if (!file.exists(count_file)) {
  count_file <- file.path(project_dir, "results/gene_counts.csv")
}

metadata_file <- file.path(project_dir, "data/real_sample_metadata.csv")
if (!file.exists(metadata_file)) {
  metadata_file <- file.path(project_dir, "metadata/real_sample_metadata.csv")
}

if (!file.exists(count_file) || !file.exists(metadata_file)) {
  stop("Could not find the gene counts or sample metadata.")
}

results_dir <- file.path(project_dir, "results")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

# Read the raw gene counts and sample information
counts <- read.csv(count_file, row.names = 1, check.names = FALSE)
samples <- read.csv(metadata_file, row.names = 1)

# Check that the samples are the six used in our comparison
sample_ids <- c(
  "ERR4553381", "ERR4553382", "ERR4553383",
  "ERR4553389", "ERR4553390", "ERR4553391"
)

stopifnot(
  setequal(colnames(counts), sample_ids),
  setequal(rownames(samples), sample_ids),
  !anyNA(counts),
  !anyDuplicated(rownames(counts))
)

# DESeq2 needs raw, non-negative integer counts
count_matrix <- as.matrix(counts)

stopifnot(
  is.numeric(count_matrix),
  all(is.finite(count_matrix)),
  all(count_matrix >= 0),
  all(count_matrix == round(count_matrix)),
  all(count_matrix <= .Machine$integer.max)
)

storage.mode(count_matrix) <- "integer"

# Make sure metadata is in the same order as the count matrix
samples <- samples[colnames(count_matrix), , drop = FALSE]

# Use the original strain as the reference group
samples$condition <- factor(
  samples$condition,
  levels = c("Chassis_F", "E_Chassis_F")
)

stopifnot(
  !anyNA(samples$condition),
  all(table(samples$condition) == 3),
  identical(colnames(count_matrix), rownames(samples))
)

# Create the DESeq2 dataset
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = samples,
  design = ~ condition
)

# Remove genes that have no counts in any sample
total_genes <- nrow(dds)
dds <- dds[rowSums(counts(dds)) > 0, ]

# Run DESeq2
dds <- DESeq(dds)

# Compare evolved yeast against the original strain
res <- results(
  dds,
  contrast = c("condition", "E_Chassis_F", "Chassis_F"),
  alpha = 0.05
)

# Save the full differential expression results
results_df <- as.data.frame(res)
results_df$gene_id <- rownames(results_df)
results_df <- results_df[, c("gene_id", setdiff(names(results_df), "gene_id"))]

write.csv(
  results_df,
  file.path(results_dir, "DESeq2_fumarate_results.csv"),
  row.names = FALSE
)

# Save the dataset for the PCA and sample-distance analysis
saveRDS(dds, file.path(results_dir, "DESeq2_fumarate_dds.rds"))

# Count genes that meet our statistical thresholds
valid <- !is.na(res$padj) & !is.na(res$log2FoldChange)

significant <- valid & res$padj < 0.05

upregulated <- significant & res$log2FoldChange >= 1
downregulated <- significant & res$log2FoldChange <= -1

# Keep significance and twofold-change results separate
summary_table <- data.frame(
  metric = c(
    "initial_genes",
    "analysed_genes",
    "zero_count_genes_removed",
    "genes_with_valid_padj",
    "significant_padj_lt_0.05",
    "upregulated_padj_lt_0.05",
    "downregulated_padj_lt_0.05",
    "upregulated_padj_lt_0.05_log2FC_ge_1",
    "downregulated_padj_lt_0.05_log2FC_le_minus1",
    "both_thresholds_total"
  ),
  value = c(
    total_genes,
    nrow(dds),
    total_genes - nrow(dds),
    sum(valid),
    sum(significant),
    sum(significant & res$log2FoldChange > 0),
    sum(significant & res$log2FoldChange < 0),
    sum(upregulated),
    sum(downregulated),
    sum(upregulated | downregulated)
  )
)

write.csv(
  summary_table,
  file.path(results_dir, "DESeq2_fumarate_summary.csv"),
  row.names = FALSE
)

# Record software versions so the analysis can be reproduced
versions <- c(
  paste("R:", R.version.string),
  paste("DESeq2:", as.character(packageVersion("DESeq2"))),
  paste("Bioconductor:", as.character(BiocManager::version()))
)

writeLines(versions, file.path(results_dir, "software_versions.txt"))

# Print a short summary
cat("\nDESeq2 analysis complete\n")
print(summary_table, row.names = FALSE)
cat("\nResults saved in:", results_dir, "\n")
