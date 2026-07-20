# ============================================================
# CR-Score ESCC — scRNA Fix: Phase 2-6
# Harmony → Seurat CCA integration
# Monocle3 → skipped (not available for R 4.6)
# R 4.6.0 | Seurat 5.5.0
# ============================================================
library(Seurat)
library(ggplot2)
library(patchwork)

setwd("C:/Users/Administrator/Documents/CR-score")

merged <- readRDS("pipeline_clean_s1s6/scRNA/merged_final.rds")
cat(sprintf("Loaded merged: %d cells x %d genes\n", ncol(merged), nrow(merged)))
cat(sprintf("Patients: %s\n", paste(unique(merged$orig.ident), collapse=", ")))

# ============================================================
# Phase 2: Epithelial cluster identification via DotPlot
# Manual cluster selection (not module score threshold)
# ============================================================

epi_markers <- c("EPCAM","KRT19","KRT18","KRT5","KRT8","TP63")

svglite("figures_v3/scRNA_dotplot_epi_markers.svg", width=10, height=6)
print(DotPlot(merged, features = epi_markers, group.by = "seurat_clusters") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)))
dev.off()

png("figures_v3/scRNA_dotplot_epi_markers.png", width=10, height=6, units="in", res=300)
print(DotPlot(merged, features = epi_markers, group.by = "seurat_clusters") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)))
dev.off()

# Check EPCAM average expression per cluster
avg_epcam <- AverageExpression(merged, features = "EPCAM", group.by = "seurat_clusters")$RNA
cat("\n=== EPCAM avg expression per cluster ===\n")
print(sort(avg_epcam[1, ], decreasing = TRUE))

avg_krt19 <- AverageExpression(merged, features = "KRT19", group.by = "seurat_clusters")$RNA
cat("\n=== KRT19 avg expression per cluster ===\n")
print(sort(avg_krt19[1, ], decreasing = TRUE))

avg_krt5 <- AverageExpression(merged, features = "KRT5", group.by = "seurat_clusters")$RNA
cat("\n=== KRT5 avg expression per cluster ===\n")
print(sort(avg_krt5[1, ], decreasing = TRUE))

# === MANUAL CLUSTER SELECTION ===
epcam_cutoff <- 0.5
epi_clusters <- names(which(avg_epcam[1, ] > epcam_cutoff))
if(length(epi_clusters) == 0) {
  n_clust <- ncol(avg_epcam)
  top_n <- ceiling(n_clust / 2)
  epi_clusters <- names(sort(avg_epcam[1, ], decreasing = TRUE))[1:top_n]
}
cat(sprintf("\nSelected epithelial clusters: %s\n", paste(epi_clusters, collapse=", ")))

merged[["cell_type"]] <- ifelse(merged[["seurat_clusters"]][,1] %in% epi_clusters,
                                 "Epithelial", "Non_epithelial")
cat(sprintf("Epithelial: %d | Non-epithelial: %d\n",
            sum(merged[["cell_type"]] == "Epithelial"),
            sum(merged[["cell_type"]] != "Epithelial")))

svglite("figures_v3/scRNA_UMAP_epi_vs_nonepi.svg", width=8, height=6)
print(DimPlot(merged, group.by = "cell_type",
        cols = c("Epithelial"="#CC3333","Non_epithelial"="#B0B0B0")))
dev.off()

png("figures_v3/scRNA_UMAP_epi_vs_nonepi.png", width=8, height=6, units="in", res=300)
print(DimPlot(merged, group.by = "cell_type",
        cols = c("Epithelial"="#CC3333","Non_epithelial"="#B0B0B0")))
dev.off()

cat("\n=== Phase 2 DONE ===\n")
