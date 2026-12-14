#!/usr/bin/env Rscript
# Person B: reproducible DESeq2 comparison of evolved vs original fumarate yeast.
# Usage on CREATE: Rscript ~/rnaseq-person-b/scripts/deseq2_fumarate.R
# Optional: RNASEQ_PROJECT_DIR=/path/to/Bioinf_13 Rscript scripts/deseq2_fumarate.R
# Required inputs: raw integer counts for six runs, and sample-to-condition mapping.

local_lib <- path.expand('~/R/library-4.5')
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))
suppressPackageStartupMessages(library(DESeq2))

root <- normalizePath(path.expand(Sys.getenv('RNASEQ_PROJECT_DIR', '~/rnaseq-person-b')),
                      mustWork = TRUE)
choose_file <- function(paths) {
  found <- paths[file.exists(paths)]
  if (!length(found)) stop('Input not found. Looked in: ', paste(paths, collapse = ', '))
  found[1]
}
count_file <- choose_file(file.path(root, c('data/gene_counts.csv', 'results/gene_counts.csv')))
metadata_file <- choose_file(file.path(root, c('data/real_sample_metadata.csv',
                                               'metadata/real_sample_metadata.csv')))
results_dir <- file.path(root, 'results')
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

count_df <- read.csv(count_file, row.names = 1, check.names = FALSE)
metadata <- read.csv(metadata_file, row.names = 1, check.names = FALSE)
expected <- c('ERR4553381','ERR4553382','ERR4553383',
              'ERR4553389','ERR4553390','ERR4553391')
stopifnot(identical(sort(colnames(count_df)), sort(expected)))
stopifnot(setequal(rownames(metadata), expected))
stopifnot('condition' %in% colnames(metadata))
stopifnot(!anyNA(count_df), !anyDuplicated(rownames(count_df)))
stopifnot(all(vapply(count_df, is.numeric, logical(1))))
count_matrix <- as.matrix(count_df)
stopifnot(all(is.finite(count_matrix)), all(count_matrix >= 0),
          all(count_matrix == round(count_matrix)))
if (any(count_matrix > .Machine$integer.max)) stop('Counts exceed R integer capacity')
storage.mode(count_matrix) <- 'integer'
metadata <- metadata[colnames(count_matrix), , drop = FALSE]
metadata$condition <- factor(metadata$condition,
                             levels = c('Chassis_F', 'E_Chassis_F'))
stopifnot(!anyNA(metadata$condition),
          identical(as.integer(table(metadata$condition)), c(3L, 3L)),
          identical(colnames(count_matrix), rownames(metadata)))

# DESeq2 models raw counts by a negative binomial distribution. The first
# factor level, original Chassis_F, is the reference group.
dds <- DESeqDataSetFromMatrix(countData = count_matrix,
                              colData = metadata, design = ~ condition)
original_gene_count <- nrow(dds)
dds <- dds[rowSums(counts(dds)) > 0, ]
dds <- DESeq(dds)
res <- results(dds, contrast = c('condition','E_Chassis_F','Chassis_F'),
               alpha = 0.05)
result_table <- as.data.frame(res)
result_table$gene_id <- rownames(result_table)
result_table <- result_table[, c('gene_id', setdiff(names(result_table), 'gene_id'))]
write.csv(result_table, file.path(results_dir, 'DESeq2_fumarate_results.csv'),
          row.names = FALSE)
saveRDS(dds, file.path(results_dir, 'DESeq2_fumarate_dds.rds'))

# These are TWO DIFFERENT criteria, and must not be conflated in the paper.
valid <- !is.na(res$padj) & !is.na(res$log2FoldChange)
significant <- valid & res$padj < 0.05
up_twofold <- significant & res$log2FoldChange >= 1
down_twofold <- significant & res$log2FoldChange <= -1
metrics <- data.frame(
  metric = c('initial_genes','analysed_genes','zero_count_genes_removed',
             'genes_with_valid_padj','significant_padj_lt_0.05',
             'upregulated_padj_lt_0.05','downregulated_padj_lt_0.05',
             'upregulated_padj_lt_0.05_log2FC_ge_1',
             'downregulated_padj_lt_0.05_log2FC_le_minus1',
             'both_thresholds_total'),
  value = c(original_gene_count, nrow(dds), original_gene_count-nrow(dds),
            sum(valid),sum(significant),
            sum(significant & res$log2FoldChange > 0),
            sum(significant & res$log2FoldChange < 0),
            sum(up_twofold),sum(down_twofold),sum(up_twofold|down_twofold))
)
write.csv(metrics, file.path(results_dir,'DESeq2_fumarate_summary.csv'), row.names=FALSE)
writeLines(c(paste('R:', R.version.string),
             paste('DESeq2:', as.character(packageVersion('DESeq2'))),
             paste('Bioconductor:', as.character(BiocManager::version()))),
           file.path(results_dir, 'software_versions.txt'))
cat('\n--- REPRODUCIBLE DESeq2 RESULTS ---\n')
print(metrics, row.names=FALSE)
cat('\nSaved to:', results_dir, '\n')
