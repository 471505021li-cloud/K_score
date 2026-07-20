# ============================================================
# Nature-Figure Regeneration: Batch 1 ? scRNA epi-based figures
# R 4.6.0 | 2026-06-12
# Loads epi RDS once, regenerates all ggplot2 figures with Nature palette
# ============================================================
suppressPackageStartupMessages({
  library(ggplot2)
  library(Seurat)
  library(patchwork)
  library(svglite)
  library(ggrepel)
})
setwd("C:/Users/Administrator/Documents/CR-score")

# Nature palette
NBL <- "#0F4D92"; NRD <- "#B64342"; NGN <- "#2E7D32"; NGY <- "#767676"; NDK <- "#333333"

cat("Loading epi RDS...\n")
epi <- readRDS("pipeline_clean_s1s6/scRNA/epi_final_with_modules.rds")
cat(sprintf("Loaded: %d cells\n", ncol(epi)))

mod2_genes <- c("HDAC2","HDAC5","HDAC6","HDAC9","KAT2B","KAT5","KAT7","KAT8","RUVBL1","RUVBL2","ACTR5")
cr_genes <- c("HDAC1","HDAC2","HDAC3","HDAC5","HDAC6","HDAC7","HDAC8","HDAC9","HDAC10","HDAC11",
              "CREBBP","EP300","GTF3C1","KAT2A","KAT2B","KAT5","KAT6A","KAT6B","KAT7","KAT8","CLOCK",
              "INO80","RUVBL1","RUVBL2","ACTR5","ACTR8")

# K_group
k_scores <- epi[["Keratinscore1"]][,1]
epi[["K_group"]] <- ifelse(k_scores > median(k_scores), "K_high", "K_low")

# Nature theme helper
nature_theme <- theme_minimal(base_size=9) +
  theme(plot.title=element_text(color=NDK, face="bold", size=10),
        plot.subtitle=element_text(color=NGY, size=8),
        panel.grid.minor=element_blank(),
        legend.position="none")

cat("\n>>> Fig: scRNA_volcano_CR_by_Kgroup\n")
cr_avail <- intersect(cr_genes, rownames(epi))
Idents(epi) <- "K_group"
results <- do.call(rbind, lapply(cr_avail, function(g) {
  de <- FindMarkers(epi, ident.1="K_high", ident.2="K_low", features=g, logfc.threshold=0, min.pct=0.01)
  if(nrow(de)>0) data.frame(gene=g, logFC=de[1,"avg_log2FC"], pvalue=de[1,"p_val"], pct_high=de[1,"pct.1"], pct_low=de[1,"pct.2"])
}))
results$significant <- results$pvalue < 0.05
results$neg_log_p <- -log10(pmax(results$pvalue, 1e-300))
results$label <- ifelse(results$significant, results$gene, "")
bulk_sig <- c("HDAC2","HDAC3","HDAC6","HDAC7","HDAC9","HDAC10","KAT2B","KAT6A","KAT6B","KAT7","KAT8","GTF3C1","HDAC8","HDAC11","CREBBP","KAT2A","RUVBL1","ACTR8")
results$in_bulk <- results$gene %in% bulk_sig
n_overlap <- sum(results$significant & results$in_bulk)

svglite("pipeline_clean_s1s6/figures_v3/scRNA_volcano_CR_by_Kgroup.svg", width=9, height=7)
print(ggplot(results, aes(x=logFC, y=neg_log_p, color=in_bulk)) +
  geom_point(size=2.5, alpha=0.8) +
  geom_vline(xintercept=0, linetype="dashed", color=NGY, linewidth=0.4) +
  geom_hline(yintercept=-log10(0.05), linetype="dashed", color=NGY, linewidth=0.4) +
  geom_text_repel(aes(label=label), size=3, max.overlaps=20, color=NDK) +
  scale_color_manual(values=c("TRUE"=NRD,"FALSE"=NGY)) +
  labs(x="log2FC (K_high vs K_low)", y="-log10(P)",
       title="CR Gene Expression: K-high vs K-low Epithelial Cells",
       subtitle=sprintf("%d/%d CR genes DE | %d/%d overlap with bulk signature", sum(results$significant), nrow(results), n_overlap, sum(results$significant))) +
  nature_theme + theme(legend.position=c(0.15,0.9), legend.title=element_blank()))
dev.off()

cat(">>> Fig: scRNA_barplot_CR_logFC\n")
results <- results[order(results$logFC), ]
results$gene <- factor(results$gene, levels=results$gene)
results$sig_mark <- ifelse(results$significant, "*", "")
svglite("pipeline_clean_s1s6/figures_v3/scRNA_barplot_CR_logFC.svg", width=10, height=7)
print(ggplot(results, aes(x=logFC, y=gene, fill=in_bulk)) +
  geom_bar(stat="identity", width=0.7) +
  geom_text(aes(label=sig_mark, x=ifelse(logFC>0, logFC+0.06, logFC-0.06)), size=3.5, vjust=0.75) +
  geom_vline(xintercept=0, linewidth=0.4) +
  scale_fill_manual(values=c("TRUE"=NRD,"FALSE"=NGY)) +
  labs(x=expression(log[2]~"FC (K_high vs K_low)"), y="",
       title="CR Gene DE: K-high vs K-low Epithelial",
       subtitle=sprintf("%d/%d genes DE (P<0.05)", sum(results$significant), nrow(results))) +
  nature_theme + theme(legend.position="bottom", legend.title=element_blank()))
dev.off()

cat(">>> Fig: scRNA_Module2_UMAP\n")
svglite("pipeline_clean_s1s6/figures_v3/scRNA_Module2_UMAP.svg", width=8, height=7)
print(FeaturePlot(epi, features="CR_module21", pt.size=0.3, order=TRUE) +
  scale_color_gradient2(low=NRD, mid="white", high=NBL, midpoint=0) +
  ggtitle("Module 2 Score UMAP") +
  theme(plot.title=element_text(color=NDK, face="bold", size=10)))
dev.off()

cat(">>> Fig: scRNA_pseudotime_UMAP\n")
svglite("pipeline_clean_s1s6/figures_v3/scRNA_pseudotime_UMAP.svg", width=8, height=7)
print(FeaturePlot(epi, features="Keratinscore1", pt.size=0.3, order=TRUE) +
  scale_color_gradient2(low=NBL, mid="white", high=NRD, midpoint=0) +
  ggtitle("Keratinization Score UMAP (Pseudotime Proxy)") +
  theme(plot.title=element_text(color=NDK, face="bold", size=10)))
dev.off()

cat(">>> Fig: scRNA_Module2_pseudotime\n")
mod2 <- epi[["CR_module21"]][,1]
df <- data.frame(K_score=k_scores, Module2=mod2)
df$K_bin <- cut(df$K_score, breaks=25)
df_smooth <- aggregate(Module2 ~ K_bin, data=df, FUN=mean)
df_smooth$K_mid <- aggregate(K_score ~ K_bin, data=df, FUN=mean)$K_score
r_mod2 <- cor(k_scores, mod2)

svglite("pipeline_clean_s1s6/figures_v3/scRNA_Module2_pseudotime.svg", width=9, height=6)
print(ggplot(df_smooth, aes(x=K_mid, y=Module2)) +
  geom_ribbon(stat="smooth", method="loess", se=TRUE, alpha=0.15, fill=NBL) +
  geom_point(color=NBL, size=2.5) +
  geom_smooth(method="loess", color=NRD, se=FALSE, linewidth=1.2) +
  geom_hline(yintercept=0, linetype="dashed", color=NGY, linewidth=0.4) +
  annotate("text", x=Inf, y=-Inf, hjust=1.1, vjust=-1.5, size=4, color=NDK,
           label=sprintf("R=%.3f", r_mod2)) +
  labs(title="Module 2 Along Keratinization Gradient",
       subtitle=sprintf("11 CR genes | n=%d epithelial cells", ncol(epi)),
       x="Keratinization Score (Basal -> Keratinized)", y="Module 2 Score") +
  nature_theme)
dev.off()

cat(">>> Fig: scRNA_Module2_vs_Kscore\n")
svglite("pipeline_clean_s1s6/figures_v3/scRNA_Module2_vs_Kscore.svg", width=8, height=6)
print(ggplot(df_smooth, aes(x=K_mid, y=Module2)) +
  geom_point(color=NBL, size=2) +
  geom_smooth(method="loess", color=NRD, se=TRUE, span=0.5) +
  geom_hline(yintercept=0, linetype="dashed", color=NGY, linewidth=0.4) +
  annotate("text", x=Inf, y=-Inf, hjust=1.1, vjust=-1, size=4, color=NDK,
           label=sprintf("R=%.3f", r_mod2)) +
  labs(title="Module 2 vs Keratinization Score (scRNA)",
       x="Keratinization Score", y="Module 2 Score") +
  nature_theme)
dev.off()

cat(">>> Fig: scRNA_CR_modules_UMAP\n")
mod1 <- epi[["CR_module11"]][,1]
p1 <- FeaturePlot(epi, "CR_module11", pt.size=0.3) + scale_color_gradient2(low=NGY, mid="white", high=NBL, midpoint=0) + ggtitle("CR Module 1 (15 genes)") + theme(plot.title=element_text(size=9))
p2 <- FeaturePlot(epi, "CR_module21", pt.size=0.3) + scale_color_gradient2(low=NRD, mid="white", high=NBL, midpoint=0) + ggtitle("CR Module 2 (11 genes)") + theme(plot.title=element_text(size=9))
svglite("pipeline_clean_s1s6/figures_v3/scRNA_CR_modules_UMAP.svg", width=14, height=6.5)
print(wrap_plots(p1, p2, ncol=2))
dev.off()

cat(">>> Fig: scRNA_UMAP_Kscore_CRscore_epi (missing from list)\n")
p1 <- FeaturePlot(epi, "Keratinscore1", pt.size=0.3) + scale_color_gradient2(low=NBL, mid="white", high=NRD, midpoint=0) + ggtitle("Keratinization Score") + theme(plot.title=element_text(size=9))
p2 <- FeaturePlot(epi, "CRscore1", pt.size=0.3) + scale_color_gradient2(low=NBL, mid="white", high=NRD, midpoint=0) + ggtitle("CR Score") + theme(plot.title=element_text(size=9))
svglite("pipeline_clean_s1s6/figures_v3/scRNA_UMAP_Kscore_CRscore_epi.svg", width=14, height=6.5)
print(wrap_plots(p1, p2, ncol=2))
dev.off()

cat(">>> Fig: scRNA_Scatter_K_vs_CR_epi\n")
svglite("pipeline_clean_s1s6/figures_v3/scRNA_Scatter_K_vs_CR_epi.svg", width=8, height=7)
r_kcr <- cor(epi[["Keratinscore1"]][,1], epi[["CRscore1"]][,1])
print(FeatureScatter(epi, "Keratinscore1", "CRscore1", pt.size=0.3) +
  geom_smooth(method="lm", color=NRD, se=TRUE) +
  annotate("text", x=-Inf, y=Inf, hjust=-0.2, vjust=1.5, size=4, fontface="bold",
           label=sprintf("R=%.3f", r_kcr)) +
  labs(title="K-score vs CR-score in Epithelial Cells") +
  theme(plot.title=element_text(color=NDK, face="bold", size=10)))
dev.off()

cat(">>> Fig: scRNA_heatmap_CR_Kgroup\n")
DefaultAssay(epi) <- "RNA"
epi <- ScaleData(epi, verbose=FALSE)
sig_genes <- results$gene[results$significant]
svglite("pipeline_clean_s1s6/figures_v3/scRNA_heatmap_CR_Kgroup.svg", width=11, height=8)
hm <- DoHeatmap(epi, features=sig_genes, group.by="K_group", size=3) +
  scale_fill_gradient2(low=NBL, mid="white", high=NRD) +
  ggtitle("CR Genes: K_high vs K_low Epithelial") +
  theme(plot.title=element_text(color=NDK, face="bold", size=10))
print(hm)
dev.off()

cat(">>> Fig: scRNA_UMAP_epi_subclusters_cca\n")
svglite("pipeline_clean_s1s6/figures_v3/scRNA_UMAP_epi_subclusters_cca.svg", width=8, height=7)
print(DimPlot(epi, group.by="seurat_clusters", label=TRUE) +
  ggtitle("Epithelial Subclusters (CCA-integrated)") +
  theme(plot.title=element_text(color=NDK, face="bold", size=10)))
dev.off()

cat(sprintf("\n=== EPI BATCH DONE: %d figures regenerated ===\n", 11))
suppressWarnings(sessionInfo())
