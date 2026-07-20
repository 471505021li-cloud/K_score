library(pheatmap); library(svglite)
setwd("C:/Users/Administrator/Documents/CR-score")
NBL <- "#0F4D92"; NRD <- "#B64342"

cr <- read.csv("pipeline_clean_s1s6/scRNA/cr_correlation_matrix.csv", row.names=1)
cr_mat <- as.matrix(cr)

# Compute hclust for consistent ordering
hc <- hclust(as.dist(1 - cor(cr_mat)), method="ward.D2")

hm <- pheatmap(cr_mat, clustering_method="ward.D2",
  color=colorRampPalette(c(NBL,"white",NRD))(100),
  breaks=seq(-0.3, 0.3, length.out=101), fontsize=9,
  main="CR Gene Co-expression Matrix (scRNA, n=10,374)", silent=TRUE)

# SVG via grid.draw
svglite("pipeline_clean_s1s6/figures_v3/Fig4A_correlation_heatmap.svg", width=10, height=9)
grid::grid.newpage()
grid::grid.draw(hm$gtable)
dev.off()

# PNG via grid.draw
png("pipeline_clean_s1s6/figures_v3/Fig4A_correlation_heatmap.png", width=10, height=9, units="in", res=300)
grid::grid.newpage()
grid::grid.draw(hm$gtable)
dev.off()

cat(sprintf("SVG: %.1f KB | PNG: %.1f KB\n",
  file.info("pipeline_clean_s1s6/figures_v3/Fig4A_correlation_heatmap.svg")$size/1024,
  file.info("pipeline_clean_s1s6/figures_v3/Fig4A_correlation_heatmap.png")$size/1024))
cat("Heatmap fully regenerated.\n")
