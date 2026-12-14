#!/usr/bin/env Rscript
# Draw the final sample-distance heatmap with a colour legend.

.libPaths(c(path.expand("~/R/library-4.5"), .libPaths()))
suppressPackageStartupMessages(library(ggplot2))

# Find the project folder
root <- path.expand(
  Sys.getenv("RNASEQ_PROJECT_DIR", "~/rnaseq-person-b")
)

# Read the distance matrix from the validation script
distance <- as.matrix(read.csv(
  file.path(root, "results", "sample_distance_matrix.csv"),
  row.names = 1,
  check.names = FALSE
))

# Keep similar samples next to each other.
sample_clusters <- hclust(as.dist(distance))
order <- sample_clusters$labels[sample_clusters$order]

# Put the distances into a format ggplot can use.
df <- as.data.frame(as.table(distance))
colnames(df) <- c("Sample1", "Sample2", "Distance")

df$Sample1 <- factor(df$Sample1, levels = order)
df$Sample2 <- factor(df$Sample2, levels = rev(order))

# Draw the heatmap and show what the colours mean.
p <- ggplot(df, aes(Sample1, Sample2, fill = Distance)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  scale_fill_gradientn(
    colours = hcl.colors(100, "YlOrRd"),
    limits = c(0, max(distance)),
    name = "Euclidean\ndistance\n(VST counts)"
  ) +
  coord_equal() +
  labs(
    title = "Sample distances: fumarate RNA-seq",
    subtitle = "Hierarchically ordered samples",
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )

ggsave(
  file.path(root, "figures", "Sample_distance_heatmap_final.png"),
  p,
  width = 9,
  height = 7,
  dpi = 300
)

cat("Heatmap with colour legend saved successfully!\n")
