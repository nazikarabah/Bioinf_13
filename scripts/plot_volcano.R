#!/usr/bin/env Rscript
# Volcano plot generated exclusively from the DESeq2 result table.
# Positive log2 fold changes = higher expression in evolved yeast.
local_lib <- path.expand('~/R/library-4.5')
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))
suppressPackageStartupMessages(library(ggplot2))
root <- normalizePath(path.expand(Sys.getenv('RNASEQ_PROJECT_DIR','~/rnaseq-person-b')),
                      mustWork=TRUE)
fig_dir <- file.path(root,'figures')
dir.create(fig_dir, showWarnings=FALSE, recursive=TRUE)
res <- read.csv(file.path(root,'results','DESeq2_fumarate_results.csv'),
                check.names=FALSE)
stopifnot(all(c('padj','log2FoldChange') %in% names(res)))
# Exclude genes with NA adjusted p-values from the drawable set.
res <- res[is.finite(res$padj) & is.finite(res$log2FoldChange), ,drop=FALSE]
res$classification <- 'Not meeting both thresholds'
res$classification[res$padj < 0.05 & res$log2FoldChange >= 1] <- 'Upregulated'
res$classification[res$padj < 0.05 & res$log2FoldChange <= -1] <- 'Downregulated'
res$classification <- factor(res$classification,
  levels=c('Not meeting both thresholds','Upregulated','Downregulated'))
counts <- table(res$classification)
# Extremely small adjusted p-values are capped at the smallest positive double
# solely for plotting; this never changes significance classifications.
res$minus_log10_padj <- -log10(pmax(res$padj,.Machine$double.xmin))
labels <- c(
  'Not meeting both thresholds'=paste0('Not meeting both (n=',counts[1],')'),
  'Upregulated'=paste0('Upregulated (n=',counts[2],')'),
  'Downregulated'=paste0('Downregulated (n=',counts[3],')'))
colors <- c('Not meeting both thresholds'='grey75',
            'Upregulated'='#D55E00','Downregulated'='#0072B2')
# Plot neutral points first so significant points remain visible on top.
neutral <- res[res$classification=='Not meeting both thresholds',,drop=FALSE]
selected <- res[res$classification!='Not meeting both thresholds',,drop=FALSE]
p <- ggplot() +
  geom_point(data=neutral,aes(log2FoldChange,minus_log10_padj,colour=classification),
             size=1.25,alpha=0.45) +
  geom_point(data=selected,aes(log2FoldChange,minus_log10_padj,colour=classification),
             size=1.5,alpha=0.75) +
  geom_vline(xintercept=c(-1,1),linetype='dashed',colour='grey35') +
  geom_hline(yintercept=-log10(0.05),linetype='dashed',colour='grey35') +
  scale_colour_manual(values=colors,breaks=names(labels),labels=unname(labels),
                      name='Gene classification',drop=FALSE) +
  labs(title='Differential expression in evolved fumarate-producing yeast',
       subtitle='DESeq2: E_Chassis_F versus Chassis_F',
       x='log2 fold change (evolved / original)',
       y=expression(-log[10]('BH-adjusted p-value'))) +
  theme_bw(base_size=12) +
  theme(plot.title=element_text(face='bold'),legend.position='bottom',
        legend.title=element_text(face='bold'))
ggsave(file.path(fig_dir,'Volcano_fumarate_final.png'),p,width=9,height=6,dpi=300)
cat('Final volcano saved. Counts (among genes with valid adjusted p):\n')
print(counts)
