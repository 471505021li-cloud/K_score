library(Seurat)
library(ggplot2)
library(patchwork)
setwd("C:/Users/Administrator/Documents/CR-score")
dir.create("pipeline_clean_s1s6/figures_v3", showWarnings=FALSE, recursive=TRUE)

cat("\n>>> Phase 2: Identifying epithelial clusters\n")
merged <- readRDS("pipeline_clean_s1s6/scRNA/merged_final.rds")
cat(sprintf("Loaded: %d cells x %d genes\n", ncol(merged), nrow(merged)))

# Strip Seurat v5 'g' prefix from cluster names
cluster_char <- gsub("^g", "", as.character(merged[["seurat_clusters"]][,1]))
merged[["cluster_char"]] <- cluster_char

epi_markers <- c("EPCAM","KRT19","KRT18","KRT5","KRT8","TP63")

png("pipeline_clean_s1s6/figures_v3/scRNA_dotplot_epi_markers.png", width=10, height=6, units="in", res=300)
print(DotPlot(merged, features=epi_markers, group.by="seurat_clusters") + RotatedAxis() + ggtitle("Epithelial Markers per Cluster"))
dev.off()

avg_epcam <- AverageExpression(merged, features="EPCAM", group.by="seurat_clusters")$RNA
avg_krt19 <- AverageExpression(merged, features="KRT19", group.by="seurat_clusters")$RNA
cat("\nEPCAM avg per cluster:\n"); print(sort(avg_epcam[1,], decreasing=TRUE))
cat("\nKRT19 avg per cluster:\n"); print(sort(avg_krt19[1,], decreasing=TRUE))

# Select clusters: EPCAM mean > 0.5 (adjusted for Seurat v5 'g' prefix)
epcam_cutoff <- 0.5
epi_clusters_g <- names(which(avg_epcam[1,] > epcam_cutoff))
epi_clusters <- gsub("^g", "", epi_clusters_g)
if(length(epi_clusters) == 0) {
  n_clust <- ncol(avg_epcam)
  top_n <- ceiling(n_clust/2)
  epi_clusters_g <- names(sort(avg_epcam[1,], decreasing=TRUE))[1:top_n]
  epi_clusters <- gsub("^g", "", epi_clusters_g)
}
cat(sprintf("Epithelial clusters: %s\n", paste(epi_clusters, collapse=", ")))

# Use cluster_char (without g prefix) for matching -- use $ for Seurat v5
merged$cell_type <- ifelse(cluster_char %in% epi_clusters, "Epithelial", "Non_epithelial")
n_epi <- sum(merged$cell_type == "Epithelial")
n_non <- sum(merged$cell_type != "Epithelial")
cat(sprintf("Epithelial: %d | Non-epithelial: %d\n", n_epi, n_non))

png("pipeline_clean_s1s6/figures_v3/scRNA_UMAP_epi_vs_nonepi.png", width=8, height=6, units="in", res=300)
print(DimPlot(merged, group.by="cell_type", cols=c("Epithelial"="#CC3333","Non_epithelial"="#B0B0B0")))
dev.off()
cat("Phase 2 DONE\n")

# --------------------------------------
# Phase 3: Epithelial re-clustering (CCA)
# --------------------------------------
cat("\n>>> Phase 3: Epithelial re-clustering (CCA integration)\n")
epi <- subset(merged, subset=cell_type=="Epithelial")
cat(sprintf("Epithelial cells: %d\n", ncol(epi)))
stopifnot(ncol(epi) >= 50)

DefaultAssay(epi) <- "RNA"
epi_list <- SplitObject(epi, split.by="orig.ident")
epi_list <- lapply(epi_list, function(x) SCTransform(x, vst.flavor="v2", verbose=FALSE))

integ_features <- SelectIntegrationFeatures(epi_list, nfeatures=2000)
epi_list <- PrepSCTIntegration(epi_list, anchor.features=integ_features)
integ_anchors <- FindIntegrationAnchors(epi_list, normalization.method="SCT", anchor.features=integ_features)
epi <- IntegrateData(integ_anchors, normalization.method="SCT")

DefaultAssay(epi) <- "integrated"
epi <- RunPCA(epi, npcs=30, verbose=FALSE)
epi <- RunUMAP(epi, reduction="pca", dims=1:30, verbose=FALSE)
epi <- FindNeighbors(epi, reduction="pca", dims=1:30, verbose=FALSE)
set.seed(123); epi <- FindClusters(epi, resolution=0.5, verbose=FALSE)

png("pipeline_clean_s1s6/figures_v3/scRNA_UMAP_epi_subclusters_cca.png", width=8, height=6, units="in", res=300)
print(DimPlot(epi, group.by="seurat_clusters", label=TRUE) + ggtitle("Epithelial subclusters (CCA-integrated)"))
dev.off()

png("pipeline_clean_s1s6/figures_v3/scRNA_UMAP_epi_by_patient_cca.png", width=10, height=6, units="in", res=300)
print(DimPlot(epi, group.by="orig.ident") + ggtitle("Epithelial cells by Patient"))
dev.off()

saveRDS(epi, "pipeline_clean_s1s6/scRNA/epi_harmony.rds")
cat("Phase 3 DONE\n")

# --------------------------------------
# Phase 4: Module scores
# --------------------------------------
cat("\n>>> Phase 4: Module scores\n")
DefaultAssay(epi) <- "RNA"
epi <- NormalizeData(epi, verbose=FALSE)

krt_genes <- c("KRT1","KRT5","KRT10","KRT14","KRT16","KRT17","KRT6A","KRT75",
               "IVL","LOR","SPRR1A","SPRR1B","SPRR2D","SPRR2E","TGM1","TGM3",
               "S100A2","S100A7","S100A8","S100A9","FLG","FLG2","DSP","DSG1","DSG3")
cr_genes <- c("HDAC1","HDAC2","HDAC3","HDAC5","HDAC6","HDAC7","HDAC8","HDAC9",
              "HDAC10","HDAC11","CREBBP","EP300","GTF3C1","KAT2A","KAT2B","KAT5",
              "KAT6A","KAT6B","KAT7","KAT8","CLOCK","INO80","RUVBL1","RUVBL2","ACTR5","ACTR8")

krt_avail <- intersect(krt_genes, rownames(epi))
cr_avail <- intersect(cr_genes, rownames(epi))
cat(sprintf("KRT: %d/%d | CR: %d/%d\n", length(krt_avail), length(krt_genes), length(cr_avail), length(cr_genes)))

epi <- AddModuleScore(epi, features=list(krt_avail), name="Keratinscore")
epi <- AddModuleScore(epi, features=list(cr_avail), name="CRscore")

p1 <- FeaturePlot(epi, "Keratinscore1", pt.size=0.3) + scale_color_gradient2(low="#3366CC",mid="white",high="#CC3333",midpoint=0)
p2 <- FeaturePlot(epi, "CRscore1", pt.size=0.3) + scale_color_gradient2(low="#3366CC",mid="white",high="#CC3333",midpoint=0)
png("pipeline_clean_s1s6/figures_v3/scRNA_UMAP_Kscore_CRscore_epi.png", width=14, height=6, units="in", res=300)
print(p1 | p2)
dev.off()

cor_result <- cor.test(epi[["Keratinscore1"]][,1], epi[["CRscore1"]][,1])
cat(sprintf("K vs CR: R=%.4f, P=%.2e, n=%d\n", cor_result$estimate, cor_result$p.value, ncol(epi)))

png("pipeline_clean_s1s6/figures_v3/scRNA_Scatter_K_vs_CR_epi.png", width=8, height=7, units="in", res=300)
print(FeatureScatter(epi, "Keratinscore1", "CRscore1", pt.size=0.3) +
  geom_smooth(method="lm", color="#CC3333", se=TRUE) +
  annotate("text", x=-Inf, y=Inf, hjust=-0.2, vjust=1.5, size=5, fontface="bold",
           label=sprintf("R=%.3f\nP=%.2e", cor_result$estimate, cor_result$p.value)))
dev.off()
cat("Phase 4 DONE\n")

cat("\n>>> Phase 5 SKIPPED: monocle3 unavailable for R 4.6\n")

# --------------------------------------
# Phase 6: Save
# --------------------------------------
cat("\n>>> Phase 6: Saving outputs\n")
saveRDS(epi, "pipeline_clean_s1s6/scRNA/epi_final.rds")

write.csv(data.frame(
  cell = colnames(epi),
  patient = epi[["orig.ident"]][,1],
  cluster = epi[["seurat_clusters"]][,1],
  K_score = epi[["Keratinscore1"]][,1],
  CR_score = epi[["CRscore1"]][,1],
  stringsAsFactors = FALSE
), "pipeline_clean_s1s6/scRNA/epi_cell_scores_fixed.csv", row.names=FALSE)

cat(sprintf("\n=== ALL DONE ===\n"))
cat(sprintf("Epithelial cells: %d\n", ncol(epi)))
cat(sprintf("K vs CR: R=%.4f, P=%.2e\n", cor_result$estimate, cor_result$p.value))
cat("Outputs: epi_harmony.rds | epi_final.rds | epi_cell_scores_fixed.csv | 6+ figures\n\n")
sessionInfo()
