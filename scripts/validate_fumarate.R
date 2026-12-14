#!/usr/bin/env Rscript
# Independent validation of outputs + sample-to-sample distances.
local_lib <- path.expand('~/R/library-4.5')
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))
suppressPackageStartupMessages(library(DESeq2))
root <- normalizePath(path.expand(Sys.getenv('RNASEQ_PROJECT_DIR','~/rnaseq-person-b')),
                      mustWork=TRUE)
results_dir <- file.path(root,'results')
fig_dir <- file.path(root,'figures')
dir.create(fig_dir,showWarnings=FALSE,recursive=TRUE)
dds <- readRDS(file.path(results_dir,'DESeq2_fumarate_dds.rds'))
res <- results(dds,contrast=c('condition','E_Chassis_F','Chassis_F'),alpha=0.05)
stopifnot(identical(colnames(dds),rownames(as.data.frame(colData(dds)))),
          identical(as.integer(table(colData(dds)$condition)),c(3L,3L)))
valid <- !is.na(res$padj) & !is.na(res$log2FoldChange)
significant <- valid & res$padj < 0.05
up <- significant & res$log2FoldChange >= 1
down <- significant & res$log2FoldChange <= -1
cat('\n--- ANALYSIS VALIDATION ---\n')
cat('Analysed genes:',nrow(dds),'\n')
cat('Genes with valid adjusted p:',sum(valid),'\n')
cat('Significant at adjusted p < 0.05:',sum(significant),'\n')
cat('Upregulated: adjusted p < 0.05 AND log2FC >= 1:',sum(up),'\n')
cat('Downregulated: adjusted p < 0.05 AND log2FC <= -1:',sum(down),'\n')
cat('Both thresholds total:',sum(up|down),'\n')
cat('Significant but < 2-fold change:',sum(significant & !(up|down)),'\n')
cat('Invalid adjusted p-values:',sum(!valid),'\n')
# Do not assert historical counts: emit a warning if they differ.
if (nrow(dds)!=5448 || sum(significant)!=3136 || sum(up)!=420 || sum(down)!=322)
  warning('Counts differ from earlier reported results; investigate before reporting.')

vsd <- vst(dds,blind=TRUE)
distance <- as.matrix(dist(t(assay(vsd))))
write.csv(distance,file.path(results_dir,'sample_distance_matrix.csv'))
cat('\n--- SAMPLE DISTANCE MATRIX (variance-stabilised counts) ---\n')
print(round(distance,2))
# Quantify within- and between-group distances; useful alongside PCA.
cond <- as.character(colData(dds)$condition)
pairs <- which(upper.tri(distance),arr.ind=TRUE)
pair_table <- data.frame(sample_1=rownames(distance)[pairs[,1]],
  sample_2=colnames(distance)[pairs[,2]],
  relationship=ifelse(cond[pairs[,1]]==cond[pairs[,2]],
                      paste0('Within ',cond[pairs[,1]]),'Between groups'),
  distance=distance[pairs])
write.csv(pair_table,file.path(results_dir,'sample_distance_pairs.csv'),row.names=FALSE)
cat('\n--- DISTANCES BY RELATIONSHIP ---\n')
print(aggregate(distance~relationship,data=pair_table,
                FUN=function(x) c(mean=mean(x),min=min(x),max=max(x))))

# Base-R heatmap: no extra package installation required.
png(file.path(fig_dir,'Sample_distance_heatmap.png'),
    width=2300,height=2100,res=300)
heatmap(distance,Rowv=as.dendrogram(hclust(as.dist(distance))),
        Colv=as.dendrogram(hclust(as.dist(distance))),
        symm=TRUE,scale='none',col=hcl.colors(100,'YlOrRd'),
        margins=c(9,9),main='Sample distances: fumarate RNA-seq')
dev.off()
cat('\nSaved sample-distance heatmap and CSVs.\n')
