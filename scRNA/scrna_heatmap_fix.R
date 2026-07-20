library(Seurat)
library(ggplot2)
library(svglite)
setwd("C:/Users/Administrator/Documents/CR-score")

epi <- readRDS("pipeline_clean_s1s6/scRNA/epi_final.rds")
k_scores <- epi[["Keratinscore1"]][,1]
cutoff <- median(k_scores)
epi[["K_group"]] <- ifelse(k_scores > cutoff, "K_high", "K_low")

# ScaleData for DoHeatmap
DefaultAssay(epi) <- "RNA"
epi <- ScaleData(epi, verbose=FALSE)

# Heatmap
sig_genes <- c("HDAC8","EP300","HDAC1","KAT6A","KAT2A","INO80","HDAC3","HDAC11",
               "CREBBP","RUVBL1","HDAC10","CLOCK","GTF3C1","KAT5","ACTR8","KAT8","KAT7","HDAC7")

svglite("pipeline_clean_s1s6/figures_v3/scRNA_heatmap_CR_Kgroup.svg", width=12, height=8)
print(DoHeatmap(epi, features=sig_genes, group.by="K_group", size=3) +
  scale_fill_gradient2(low="#3366CC", mid="white", high="#CC3333") +
  ggtitle("CR Genes: K_high vs K_low Epithelial Cells") +
  theme(text=element_text(size=10)))
dev.off()

png("pipeline_clean_s1s6/figures_v3/scRNA_heatmap_CR_Kgroup.png", width=12, height=8, units="in", res=300)
print(DoHeatmap(epi, features=sig_genes, group.by="K_group", size=3) +
  scale_fill_gradient2(low="#3366CC", mid="white", high="#CC3333") +
  ggtitle("CR Genes: K_high vs K_low Epithelial Cells"))
dev.off()

cat("Heatmap saved\n")
