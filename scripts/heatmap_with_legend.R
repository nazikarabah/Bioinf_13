# Sample-distance heatmap with a colour-scale legend

.libPaths(c(path.expand("~/R/library-4.5"), .libPaths()))
suppressPackageStartupMessages(library(ggplot2))

# Read the sample distances already calculated
distance <- as.matrix(read.csv(
  "~/rnaseq-person-b/results/sample_distance_matrix.csv",
  row.names = 1,
  check.names = FALSE
))

# Preserve clustering-based sample order
order <- hclust(as.dist(distance))$labels[
  hclust(as.dist(distance))$order
]

# Convert matrix into plotting format
df <- as.data.frame(as.table(distance))
colnames(df) <- c("Sample1", "Sample2", "Distance")

df$Sample1 <- factor(df$Sample1, levels = order)
df$Sample2 <- factor(df$Sample2, levels = rev(order))

# Create heatmap with labelled colour scale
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
  "~/rnaseq-person-b/figures/Sample_distance_heatmap_final.png",
  p,
  width = 9,
  height = 7,
  dpi = 300
)

cat("Heatmap with colour legend saved successfully!\n")
