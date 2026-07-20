# ============================================================
# STEP 2 scRNA ? CR gene expression: Keratinized vs Basal Epithelial
# From epi_final.rds
# R 4.6.0 | Seurat 5.5.0 | 2026-06-12
# ============================================================
library(Seurat)
library(ggplot2)
library(ggrepel)
library(svglite)
setwd("C:/Users/Administrator/Documents/CR-score")
dir.create("pipeline_clean_s1s6/figures_v3", showWarnings=FALSE, recursive=TRUE)

epi <- readRDS("pipeline_clean_s1s6/scRNA/epi_final.rds")
cat(sprintf("Loaded: %d cells\n", ncol(epi)))

# ---- Step 1: Split by K_score median ----
k_scores <- epi[["Keratinscore1"]][,1]
cutoff <- median(k_scores)
epi[["K_group"]] <- ifelse(k_scores > cutoff, "K_high", "K_low")
cat(sprintf("K_high: %d | K_low: %d | Cutoff: %.4f\n",
            sum(epi[["K_group"]] == "K_high"),
            sum(epi[["K_group"]] == "K_low"), cutoff))

# ---- Step 2: 26 CR genes DE (Wilcoxon) ----
cr_genes <- c("HDAC1","HDAC2","HDAC3","HDAC5","HDAC6","HDAC7","HDAC8","HDAC9",
              "HDAC10","HDAC11","CREBBP","EP300","GTF3C1","KAT2A","KAT2B","KAT5",
              "KAT6A","KAT6B","KAT7","KAT8","CLOCK","INO80","RUVBL1","RUVBL2","ACTR5","ACTR8")
cr_avail <- intersect(cr_genes, rownames(epi))
cat(sprintf("CR genes available: %d/%d\n", length(cr_avail), length(cr_genes)))

Idents(epi) <- "K_group"
results <- do.call(rbind, lapply(cr_avail, function(g) {
  de <- FindMarkers(epi, ident.1="K_high", ident.2="K_low",
                    features=g, logfc.threshold=0, min.pct=0.01)
  if (nrow(de) > 0) {
    data.frame(gene=g, logFC=de[1,"avg_log2FC"], pvalue=de[1,"p_val"],
               pct_high=de[1,"pct.1"], pct_low=de[1,"pct.2"],
               stringsAsFactors=FALSE)
  }
}))

results$significant <- results$pvalue < 0.05
results <- results[order(results$pvalue), ]

cat(sprintf("\nCR genes DE (P<0.05): %d/%d\n", sum(results$significant), nrow(results)))
print(results[,c("gene","logFC","pvalue","significant")])

# ---- Step 3: Cross-validation with Bulk ----
# Bulk 8-cohort: CR genes significantly correlated with keratinization
bulk_sig <- c("HDAC2","HDAC3","HDAC6","HDAC7","HDAC9","HDAC10",
              "KAT2B","KAT6A","KAT6B","KAT7","KAT8","GTF3C1",
              "HDAC8","HDAC11","CREBBP","KAT2A","RUVBL1","ACTR8")
sc_sig <- results$gene[results$significant]
overlap <- intersect(bulk_sig, sc_sig)

cat(sprintf("\nBulk-significant: %d genes\n", length(bulk_sig)))
cat(sprintf("scRNA-significant: %d genes\n", length(sc_sig)))
cat(sprintf("Overlap: %d genes: %s\n", length(overlap), paste(overlap, collapse=", ")))

# Fisher exact test
n_total <- 26
n_bulk <- length(bulk_sig)
n_sc <- length(sc_sig)
n_overlap <- length(overlap)
fisher_mat <- matrix(c(n_overlap, n_bulk - n_overlap,
                        n_sc - n_overlap,
                        n_total - n_bulk - n_sc + n_overlap), nrow=2)
fisher_p <- fisher.test(fisher_mat, alternative="greater")$p.value
cat(sprintf("Fisher P (overlap vs chance): %.4f\n", fisher_p))

# --- Also check direction consistency ---
merged_res <- merge(
  results[,c("gene","logFC","pvalue","significant")],
  data.frame(gene=bulk_sig, bulk=TRUE, stringsAsFactors=FALSE),
  by="gene", all.x=TRUE)
merged_res$bulk <- !is.na(merged_res$bulk)
cat(sprintf("\nDirection: %d of %d scRNA-sig genes also bulk-sig\n",
            sum(merged_res$significant & merged_res$bulk), sum(merged_res$significant)))

# ---- Step 4: Visualization ----
results$neg_log_p <- -log10(pmax(results$pvalue, 1e-300))
results$label <- ifelse(results$significant, results$gene, "")
results$in_bulk <- results$gene %in% bulk_sig

# 4a: Volcano
svglite("pipeline_clean_s1s6/figures_v3/scRNA_volcano_CR_by_Kgroup.svg", width=10, height=7)
p <- ggplot(results, aes(x=logFC, y=neg_log_p, color=in_bulk)) +
  geom_point(size=2.5, alpha=0.8) +
  geom_vline(xintercept=0, linetype="dashed", color="grey60") +
  geom_hline(yintercept=-log10(0.05), linetype="dashed", color="grey60") +
  geom_text_repel(aes(label=label), size=3.5, max.overlaps=20, color="black") +
  scale_color_manual(values=c("TRUE"="#CC3333","FALSE"="#767676"),
                     labels=c("TRUE"="Bulk-sig","FALSE"="Not bulk-sig")) +
  labs(x="log2FC (K_high vs K_low)", y="-log10(P)",
       title="CR Gene Expression: Keratinized vs Basal Epithelial Cells",
       subtitle=sprintf("Overlap with bulk: %d/%d genes, Fisher P=%.4f",
                        n_overlap, n_bulk, fisher_p),
       color="Bulk") +
  theme_minimal(base_size=12)
print(p)
dev.off()

png("pipeline_clean_s1s6/figures_v3/scRNA_volcano_CR_by_Kgroup.png", width=10, height=7, units="in", res=300)
print(p)
dev.off()

# 4b: Heatmap of significant CR genes
sig_genes <- results$gene[results$significant]
if (length(sig_genes) > 0) {
  svglite("pipeline_clean_s1s6/figures_v3/scRNA_heatmap_CR_Kgroup.svg", width=10, height=7)
  print(DoHeatmap(epi, features=sig_genes, group.by="K_group", size=3) +
    scale_fill_gradient2(low="#3366CC", mid="white", high="#CC3333") +
    ggtitle("CR Genes: K_high vs K_low Epithelial Cells"))
  dev.off()
  
  png("pipeline_clean_s1s6/figures_v3/scRNA_heatmap_CR_Kgroup.png", width=10, height=7, units="in", res=300)
  print(DoHeatmap(epi, features=sig_genes, group.by="K_group", size=3) +
    scale_fill_gradient2(low="#3366CC", mid="white", high="#CC3333") +
    ggtitle("CR Genes: K_high vs K_low Epithelial Cells"))
  dev.off()
}

# ---- 4c: Barplot of logFC for all 26 CR genes ----
results_sorted <- results[order(results$logFC), ]
results_sorted$gene <- factor(results_sorted$gene, levels=results_sorted$gene)
results_sorted$sig_mark <- ifelse(results_sorted$significant, "*", "")

svglite("pipeline_clean_s1s6/figures_v3/scRNA_barplot_CR_logFC.svg", width=10, height=7)
print(ggplot(results_sorted, aes(x=logFC, y=gene, fill=in_bulk)) +
  geom_bar(stat="identity") +
  geom_text(aes(label=sig_mark, x=ifelse(logFC>0, logFC+0.05, logFC-0.05)),
            size=5, vjust=0.7) +
  scale_fill_manual(values=c("TRUE"="#CC3333","FALSE"="#B0B0B0")) +
  labs(x="log2FC (K_high vs K_low)", y="",
       title="CR Gene Differential Expression by Keratinization Status",
       fill="Bulk-sig") +
  theme_minimal(base_size=11) +
  theme(legend.position="bottom"))
dev.off()

png("pipeline_clean_s1s6/figures_v3/scRNA_barplot_CR_logFC.png", width=10, height=7, units="in", res=300)
print(ggplot(results_sorted, aes(x=logFC, y=gene, fill=in_bulk)) +
  geom_bar(stat="identity") +
  geom_text(aes(label=sig_mark, x=ifelse(logFC>0, logFC+0.05, logFC-0.05)),
            size=5, vjust=0.7) +
  scale_fill_manual(values=c("TRUE"="#CC3333","FALSE"="#B0B0B0")) +
  labs(x="log2FC (K_high vs K_low)", y="", title="CR Gene DE by K Status") +
  theme_minimal(base_size=11) + theme(legend.position="bottom"))
dev.off()

# ---- Step 5: Save ----
write.csv(results, "pipeline_clean_s1s6/scRNA/cr_genes_K_high_vs_low.csv", row.names=FALSE)

cat("\n=== SUMMARY ===\n")
cat(sprintf("Cells: %d (tumor epithelial)\n", ncol(epi)))
cat(sprintf("K_high: %d | K_low: %d | Cutoff: %.4f\n",
            sum(epi[["K_group"]]=="K_high"), sum(epi[["K_group"]]=="K_low"), cutoff))
cat(sprintf("CR tested: %d | DE (P<0.05): %d\n", length(cr_avail), sum(results$significant)))
cat(sprintf("Overlap with bulk: %d/%d (Fisher P=%.4f)\n", n_overlap, n_bulk, fisher_p))
sessionInfo()
