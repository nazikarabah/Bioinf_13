#!/usr/bin/env Rscript
# PCA QC: variance-stabilised counts, 500 most variable genes.
# Labels are sample suffixes; full IDs are in the saved coordinates CSV.
local_lib <- path.expand('~/R/library-4.5')
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(ggplot2))
root <- normalizePath(path.expand(Sys.getenv('RNASEQ_PROJECT_DIR','~/rnaseq-person-b')),
                      mustWork=TRUE)
fig_dir <- file.path(root,'figures')
dir.create(fig_dir, showWarnings=FALSE, recursive=TRUE)
results_dir <- file.path(root,'results')
dds <- readRDS(file.path(results_dir,'DESeq2_fumarate_dds.rds'))
# blind=TRUE: exploration of sample structure independent of design.
vsd <- vst(dds, blind=TRUE)
pca <- plotPCA(vsd, intgroup='condition', ntop=500, returnData=TRUE)
percent_var <- round(100 * attr(pca,'percentVar'))
pca$short_id <- sub('^ERR455','',pca$name)   # e.g. 3381
# Explicit offsets keep nearby original-replicate labels from colliding.
offsets <- c(ERR4553381=0.65, ERR4553382=1.05, ERR4553383=-0.75,
             ERR4553389=0.65, ERR4553390=-0.65, ERR4553391=0.65)
pca$label_y <- pca$PC2 + offsets[as.character(pca$name)]
stopifnot(!anyNA(pca$label_y))
write.csv(pca, file.path(results_dir,'PCA_fumarate_coordinates.csv'), row.names=FALSE)
p <- ggplot(pca, aes(PC1,PC2,colour=condition)) +
  geom_point(size=4) +
  geom_text(aes(y=label_y,label=short_id),colour='black',size=3.5,
            show.legend=FALSE) +
  scale_colour_manual(values=c(Chassis_F='#D55E00',E_Chassis_F='#0072B2'),
                      labels=c('Original yeast','Evolved yeast'),name='Condition') +
  scale_x_continuous(expand=expansion(mult=0.12)) +
  scale_y_continuous(expand=expansion(mult=0.13)) +
  labs(title='PCA of original and evolved fumarate-producing yeast',
       subtitle='Variance-stabilised counts; 500 most variable genes',
       x=paste0('PC1 (',percent_var[1],'% variance)'),
       y=paste0('PC2 (',percent_var[2],'% variance)')) +
  theme_bw(base_size=12) +
  theme(plot.title=element_text(face='bold'),legend.position='bottom')
ggsave(file.path(fig_dir,'PCA_fumarate_final.png'),plot=p,
       width=9,height=6,dpi=300)
cat('PCA saved: PC1=',percent_var[1],'%; PC2=',percent_var[2],'%\n',sep='')
