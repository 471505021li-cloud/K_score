library(Seurat)
library(ggplot2)
library(patchwork)
library(pheatmap)
library(svglite)
setwd("C:/Users/Administrator/Documents/CR-score")
dir.create("pipeline_clean_s1s6/figures_v3", showWarnings=FALSE, recursive=TRUE)

epi <- readRDS("pipeline_clean_s1s6/scRNA/epi_final.rds")
cat(sprintf("Loaded: %d cells\n", ncol(epi)))

cr_genes <- c("HDAC1","HDAC2","HDAC3","HDAC5","HDAC6","HDAC7","HDAC8","HDAC9",
              "HDAC10","HDAC11","CREBBP","EP300","GTF3C1","KAT2A","KAT2B","KAT5",
              "KAT6A","KAT6B","KAT7","KAT8","CLOCK","INO80","RUVBL1","RUVBL2","ACTR5","ACTR8")
cr_avail <- intersect(cr_genes, rownames(epi))
cat(sprintf("CR genes: %d/%d\n", length(cr_avail), length(cr_genes)))

k_scores <- epi[["Keratinscore1"]][,1]
cutoff <- median(k_scores)
epi[["K_group"]] <- ifelse(k_scores > cutoff, "K_high", "K_low")

# Step 1: CR correlation matrix (Seurat v5: LayerData)
cr_expr <- LayerData(epi, assay="RNA", layer="data")[cr_avail, ]
cr_cor <- cor(t(as.matrix(cr_expr)), method="pearson")
cr_hclust <- hclust(as.dist(1 - cr_cor), method="ward.D2")

# Dendrogram
svglite("pipeline_clean_s1s6/figures_v3/scRNA_CR_dendrogram.svg", width=10, height=5)
plot(cr_hclust, hang=-1, main="CR Gene Hierarchical Clustering (Ward.D2)")
abline(h=0.6, col="red", lty=2)
dev.off()

png("pipeline_clean_s1s6/figures_v3/scRNA_CR_dendrogram.png", width=10, height=5, units="in", res=300)
plot(cr_hclust, hang=-1, main="CR Gene Hierarchical Clustering (Ward.D2)")
abline(h=0.6, col="red", lty=2)
dev.off()

# Heatmap
svglite("pipeline_clean_s1s6/figures_v3/scRNA_CR_correlation_heatmap.svg", width=11, height=9)
pheatmap(cr_cor, clustering_method="ward.D2",
         color=colorRampPalette(c("#3366CC","white","#CC3333"))(100),
         breaks=seq(-0.5, 0.5, length.out=101), fontsize=9,
         main=sprintf("CR Gene Co-expression (n=%d cells)", ncol(epi)), silent=TRUE)
dev.off()

png("pipeline_clean_s1s6/figures_v3/scRNA_CR_correlation_heatmap.png", width=11, height=9, units="in", res=300)
pheatmap(cr_cor, clustering_method="ward.D2",
         color=colorRampPalette(c("#3366CC","white","#CC3333"))(100),
         breaks=seq(-0.5, 0.5, length.out=101), fontsize=9,
         main=sprintf("CR Gene Co-expression (n=%d cells)", ncol(epi)), silent=TRUE)
dev.off()

# Step 2: Modules
for (kk in 2:3) {
  mods <- cutree(cr_hclust, k=kk)
  cat(sprintf("k=%d sizes: %s\n", kk, paste(table(mods), collapse=", ")))
}

k <- 2
cr_modules <- cutree(cr_hclust, k=k)
module_genes <- split(names(cr_modules), cr_modules)

cat("\nModule assignments:\n")
for (i in names(module_genes)) {
  cat(sprintf("  Module %s (%d genes): %s\n", i, length(module_genes[[i]]),
              paste(module_genes[[i]], collapse=", ")))
}

# Step 3: Module scores + UMAP
for (i in names(module_genes)) {
  epi <- AddModuleScore(epi, features=list(module_genes[[i]]), name=paste0("CR_module", i))
}

p_list <- list()
for (i in names(module_genes)) {
  p_list[[i]] <- FeaturePlot(epi, paste0("CR_module", i, "1"), pt.size=0.3) +
    scale_color_gradient2(low="#3366CC",mid="white",high="#CC3333",midpoint=0) +
    ggtitle(paste("CR Module", i))
}

svglite("pipeline_clean_s1s6/figures_v3/scRNA_CR_modules_UMAP.svg", width=14, height=7)
print(wrap_plots(p_list, ncol=2))
dev.off()

png("pipeline_clean_s1s6/figures_v3/scRNA_CR_modules_UMAP.png", width=14, height=7, units="in", res=300)
print(wrap_plots(p_list, ncol=2))
dev.off()

# Step 4: Module vs Keratinization
cat("\nModule vs K_score correlations:\n")
for (i in names(module_genes)) {
  r <- cor(epi[["Keratinscore1"]][,1], epi[[paste0("CR_module", i, "1")]][,1])
  cat(sprintf("Module %s vs K_score: R = %.4f\n", i, r))
}

cat("\nModule scores in K_high vs K_low:\n")
for (i in names(module_genes)) {
  mod_scores <- epi[[paste0("CR_module", i, "1")]][,1]
  high <- mod_scores[epi[["K_group"]] == "K_high"]
  low <- mod_scores[epi[["K_group"]] == "K_low"]
  fc <- mean(high) - mean(low)
  pval <- wilcox.test(high, low)$p.value
  cat(sprintf("Module %s: K_high=%.4f | K_low=%.4f | FC=%.4f | P=%.2e\n",
              i, mean(high), mean(low), fc, pval))
}

# Step 5: Save
saveRDS(epi, "pipeline_clean_s1s6/scRNA/epi_final_with_modules.rds")
write.csv(as.data.frame(cr_cor), "pipeline_clean_s1s6/scRNA/cr_correlation_matrix.csv")

cat(sprintf("\n=== DONE ===\n"))
cat(sprintf("Modules: %d | Genes: %d/%d | Cells: %d\n",
            k, sum(lengths(module_genes)), length(cr_avail), ncol(epi)))
sessionInfo()
