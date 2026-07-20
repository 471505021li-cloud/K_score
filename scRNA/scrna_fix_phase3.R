# ============================================================
# Phase 3: Epithelial re-clustering with CCA integration
# (Seurat CCA replaces Harmony for batch correction)
# Run AFTER Phase 2
# ============================================================
library(Seurat)
library(ggplot2)
library(patchwork)
setwd("C:/Users/Administrator/Documents/CR-score")

epi <- subset(merged, subset = cell_type == "Epithelial")
cat(sprintf("\nEpithelial cells: %d\n", ncol(epi)))

if(ncol(epi) < 50) {
  stop(sprintf("Too few epithelial cells (%d). Adjust epi_clusters selection.", ncol(epi)))
}

# Split by patient for CCA integration
DefaultAssay(epi) <- "RNA"
epi_list <- SplitObject(epi, split.by = "orig.ident")

# SCTransform each patient
epi_list <- lapply(epi_list, function(x) {
  SCTransform(x, vst.flavor = "v2", verbose = FALSE)
})

# Select integration features
integ_features <- SelectIntegrationFeatures(epi_list, nfeatures = 2000)
epi_list <- PrepSCTIntegration(epi_list, anchor.features = integ_features)

# Find anchors + integrate
integ_anchors <- FindIntegrationAnchors(epi_list, normalization.method = "SCT",
                                         anchor.features = integ_features)
epi <- IntegrateData(integ_anchors, normalization.method = "SCT")

# Dimensionality reduction on integrated data
DefaultAssay(epi) <- "integrated"
epi <- RunPCA(epi, npcs = 30, verbose = FALSE)
epi <- RunUMAP(epi, reduction = "pca", dims = 1:30, verbose = FALSE)
epi <- FindNeighbors(epi, reduction = "pca", dims = 1:30, verbose = FALSE)
set.seed(123)
epi <- FindClusters(epi, resolution = 0.5, verbose = FALSE)

# UMAP: subclusters
svglite("figures_v3/scRNA_UMAP_epi_subclusters_cca.svg", width=8, height=6)
print(DimPlot(epi, group.by = "seurat_clusters", label = TRUE) +
  ggtitle("Epithelial subclusters (CCA-integrated)"))
dev.off()

png("figures_v3/scRNA_UMAP_epi_subclusters_cca.png", width=8, height=6, units="in", res=300)
print(DimPlot(epi, group.by = "seurat_clusters", label = TRUE) +
  ggtitle("Epithelial subclusters (CCA-integrated)"))
dev.off()

# UMAP: by patient (check batch correction)
svglite("figures_v3/scRNA_UMAP_epi_by_patient_cca.svg", width=10, height=6)
print(DimPlot(epi, group.by = "orig.ident"))
dev.off()

png("figures_v3/scRNA_UMAP_epi_by_patient_cca.png", width=10, height=6, units="in", res=300)
print(DimPlot(epi, group.by = "orig.ident"))
dev.off()

saveRDS(epi, "pipeline_clean_s1s6/scRNA/epi_harmony.rds")
cat("\n=== Phase 3 DONE (CCA integration) ===\n")
