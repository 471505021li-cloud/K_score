# ============================================================
# Phase 4: K_score + CR_score on epithelial cells
# Run AFTER Phase 3
# ============================================================
library(Seurat)
library(ggplot2)
library(patchwork)
setwd("C:/Users/Administrator/Documents/CR-score")

# Load from Phase 3
epi <- readRDS("pipeline_clean_s1s6/scRNA/epi_harmony.rds")
cat(sprintf("Loaded epi: %d cells\n", ncol(epi)))

# Switch to RNA for module scoring
DefaultAssay(epi) <- "RNA"
epi <- NormalizeData(epi, verbose = FALSE)

krt_genes <- c("KRT1","KRT5","KRT10","KRT14","KRT16","KRT17","KRT6A","KRT75",
               "IVL","LOR","SPRR1A","SPRR1B","SPRR2D","SPRR2E","TGM1","TGM3",
               "S100A2","S100A7","S100A8","S100A9","FLG","FLG2","DSP","DSG1","DSG3")
cr_genes <- c("HDAC1","HDAC2","HDAC3","HDAC5","HDAC6","HDAC7","HDAC8","HDAC9",
              "HDAC10","HDAC11","CREBBP","EP300","GTF3C1","KAT2A","KAT2B","KAT5",
              "KAT6A","KAT6B","KAT7","KAT8","CLOCK","INO80","RUVBL1","RUVBL2","ACTR5","ACTR8")

krt_avail <- intersect(krt_genes, rownames(epi))
cr_avail <- intersect(cr_genes, rownames(epi))
cat(sprintf("KRT: %d/%d | CR: %d/%d\n", length(krt_avail), length(krt_genes),
            length(cr_avail), length(cr_genes)))

epi <- AddModuleScore(epi, features = list(krt_avail), name = "Keratinscore")
epi <- AddModuleScore(epi, features = list(cr_avail), name = "CRscore")

# FeaturePlot
p1 <- FeaturePlot(epi, "Keratinscore1", pt.size=0.3) +
  scale_color_gradient2(low="#3366CC",mid="white",high="#CC3333",midpoint=0)
p2 <- FeaturePlot(epi, "CRscore1", pt.size=0.3) +
  scale_color_gradient2(low="#3366CC",mid="white",high="#CC3333",midpoint=0)

svglite("figures_v3/scRNA_UMAP_Kscore_CRscore_epi.svg", width=14, height=6)
print(p1 | p2)
dev.off()

png("figures_v3/scRNA_UMAP_Kscore_CRscore_epi.png", width=14, height=6, units="in", res=300)
print(p1 | p2)
dev.off()

# Correlation
cor_result <- cor.test(epi[["Keratinscore1"]][,1], epi[["CRscore1"]][,1])
cat(sprintf("\n=== EPITHELIAL K vs CR ===\nR = %.4f\nP = %.2e\nn = %d\n",
            cor_result$estimate, cor_result$p.value, ncol(epi)))

# FeatureScatter
svglite("figures_v3/scRNA_Scatter_K_vs_CR_epi.svg", width=8, height=7)
print(FeatureScatter(epi, "Keratinscore1", "CRscore1", pt.size=0.3) +
  geom_smooth(method="lm", color="#CC3333", se=TRUE) +
  annotate("text", x=-Inf, y=Inf, hjust=-0.2, vjust=1.5, size=5, fontface="bold",
           label=sprintf("R=%.3f\nP=%.2e", cor_result$estimate, cor_result$p.value)))
dev.off()

png("figures_v3/scRNA_Scatter_K_vs_CR_epi.png", width=8, height=7, units="in", res=300)
print(FeatureScatter(epi, "Keratinscore1", "CRscore1", pt.size=0.3) +
  geom_smooth(method="lm", color="#CC3333", se=TRUE) +
  annotate("text", x=-Inf, y=Inf, hjust=-0.2, vjust=1.5, size=5, fontface="bold",
           label=sprintf("R=%.3f\nP=%.2e", cor_result$estimate, cor_result$p.value)))
dev.off()

cat("\n=== Phase 4 DONE ===\n")
