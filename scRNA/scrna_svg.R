library(Seurat)
library(ggplot2)
library(patchwork)
library(svglite)
setwd("C:/Users/Administrator/Documents/CR-score")

epi <- readRDS("pipeline_clean_s1s6/scRNA/epi_final.rds")
cat(sprintf("Loaded: %d cells\n", ncol(epi)))

# SVG 1: UMAP epithelial vs non-epithelial
merged <- readRDS("pipeline_clean_s1s6/scRNA/merged_final.rds")
merged <- subset(merged, subset=orig.ident != "Patient6_normal")
cluster_char <- gsub("^g", "", as.character(merged[["seurat_clusters"]][,1]))
avg_epcam <- AverageExpression(merged, features="EPCAM", group.by="seurat_clusters")$RNA
epi_clusters <- gsub("^g", "", names(which(avg_epcam[1,] > 0.5)))
merged$cell_type <- ifelse(cluster_char %in% epi_clusters, "Epithelial", "Non_epithelial")

svglite("pipeline_clean_s1s6/figures_v3/scRNA_UMAP_epi_vs_nonepi.svg", width=8, height=6)
print(DimPlot(merged, group.by="cell_type", cols=c("Epithelial"="#CC3333","Non_epithelial"="#B0B0B0")))
dev.off()

# SVG 2: DotPlot
epi_markers <- c("EPCAM","KRT19","KRT18","KRT5","KRT8","TP63")
svglite("pipeline_clean_s1s6/figures_v3/scRNA_dotplot_epi_markers.svg", width=10, height=6)
print(DotPlot(merged, features=epi_markers, group.by="seurat_clusters") + RotatedAxis())
dev.off()

# SVG 3: UMAP subclusters
svglite("pipeline_clean_s1s6/figures_v3/scRNA_UMAP_epi_subclusters_cca.svg", width=8, height=6)
print(DimPlot(epi, group.by="seurat_clusters", label=TRUE) + ggtitle("Epithelial subclusters (CCA)"))
dev.off()

# SVG 4: UMAP by patient
svglite("pipeline_clean_s1s6/figures_v3/scRNA_UMAP_epi_by_patient_cca.svg", width=10, height=6)
print(DimPlot(epi, group.by="orig.ident") + ggtitle("By Patient"))
dev.off()

# SVG 5: FeaturePlot K vs CR
p1 <- FeaturePlot(epi, "Keratinscore1", pt.size=0.3) + scale_color_gradient2(low="#3366CC",mid="white",high="#CC3333",midpoint=0)
p2 <- FeaturePlot(epi, "CRscore1", pt.size=0.3) + scale_color_gradient2(low="#3366CC",mid="white",high="#CC3333",midpoint=0)
svglite("pipeline_clean_s1s6/figures_v3/scRNA_UMAP_Kscore_CRscore_epi.svg", width=14, height=6)
print(p1 | p2)
dev.off()

# SVG 6: Scatter K vs CR
cor_result <- cor.test(epi[["Keratinscore1"]][,1], epi[["CRscore1"]][,1])
svglite("pipeline_clean_s1s6/figures_v3/scRNA_Scatter_K_vs_CR_epi.svg", width=8, height=7)
print(FeatureScatter(epi, "Keratinscore1", "CRscore1", pt.size=0.3) +
  geom_smooth(method="lm", color="#CC3333", se=TRUE) +
  annotate("text", x=-Inf, y=Inf, hjust=-0.2, vjust=1.5, size=5, fontface="bold",
           label=sprintf("R=%.3f\nP=%.2e", cor_result$estimate, cor_result$p.value)))
dev.off()

cat("All 6 SVGs generated\n")
