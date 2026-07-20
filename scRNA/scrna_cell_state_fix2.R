library(Seurat)
library(ggplot2)
library(svglite)
setwd("C:/Users/Administrator/Documents/CR-score")

epi <- readRDS("pipeline_clean_s1s6/scRNA/epi_final.rds")

cr_genes <- c("HDAC1","HDAC2","HDAC3","HDAC5","HDAC6","HDAC7","HDAC8","HDAC9",
              "HDAC10","HDAC11","CREBBP","EP300","GTF3C1","KAT2A","KAT2B","KAT5",
              "KAT6A","KAT6B","KAT7","KAT8","CLOCK","INO80","RUVBL1","RUVBL2","ACTR5","ACTR8")
cr_avail <- intersect(cr_genes, rownames(epi))

Idents(epi) <- "K_group"
k_scores <- epi[["Keratinscore1"]][,1]
cutoff <- median(k_scores)
epi[["K_group"]] <- ifelse(k_scores > cutoff, "K_high", "K_low")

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
results <- results[order(results$logFC), ]

# Bul k sig genes (8-cohort Fisher meta significant)
bulk_sig <- c("HDAC2","HDAC3","HDAC6","HDAC7","HDAC9","HDAC10",
              "KAT2B","KAT6A","KAT6B","KAT7","KAT8","GTF3C1",
              "HDAC8","HDAC11","CREBBP","KAT2A","RUVBL1","ACTR8")
results$in_bulk <- results$gene %in% bulk_sig

# Barplot
results$gene <- factor(results$gene, levels=results$gene)
results$sig_mark <- ifelse(results$significant, "*", "")
results$direction <- ifelse(results$logFC > 0, "Up in K_high", "Up in K_low")

svglite("pipeline_clean_s1s6/figures_v3/scRNA_barplot_CR_logFC.svg", width=11, height=7.5)
print(ggplot(results, aes(x=logFC, y=gene, fill=in_bulk)) +
  geom_bar(stat="identity", width=0.7) +
  geom_text(aes(label=sig_mark, x=ifelse(logFC>0, logFC+0.06, logFC-0.06)),
            size=4, vjust=0.75) +
  geom_vline(xintercept=0) +
  scale_fill_manual(values=c("TRUE"="#CC3333","FALSE"="#B0B0B0"),
                    labels=c("TRUE"="Bulk-sig","FALSE"="Not bulk-sig")) +
  labs(x=expression(log[2]~"FC (K_high vs K_low)"), y="",
       title="CR Gene DE: Keratinized vs Basal Epithelial",
       subtitle=sprintf("%d/%d CR genes DE (P<0.05), %d/%d overlap with bulk CR-keratinization signature",
                        sum(results$significant), nrow(results),
                        sum(results$significant & results$in_bulk), sum(results$significant)),
       fill="") +
  theme_minimal(base_size=11) + theme(legend.position="bottom"))
dev.off()

png("pipeline_clean_s1s6/figures_v3/scRNA_barplot_CR_logFC.png", width=11, height=7.5, units="in", res=300)
print(ggplot(results, aes(x=logFC, y=gene, fill=in_bulk)) +
  geom_bar(stat="identity", width=0.7) +
  geom_text(aes(label=sig_mark, x=ifelse(logFC>0, logFC+0.06, logFC-0.06)),
            size=4, vjust=0.75) +
  geom_vline(xintercept=0) +
  scale_fill_manual(values=c("TRUE"="#CC3333","FALSE"="#B0B0B0")) +
  labs(x=expression(log[2]~"FC (K_high vs K_low)"), y="",
       title="CR Gene DE: Keratinized vs Basal Epithelial",
       subtitle=sprintf("%d/%d CR genes DE (P<0.05)", sum(results$significant), nrow(results))) +
  theme_minimal(base_size=11) + theme(legend.position="bottom"))
dev.off()

# Save CSV
write.csv(results, "pipeline_clean_s1s6/scRNA/cr_genes_K_high_vs_low.csv", row.names=FALSE)
cat(sprintf("Barplot + CSV saved. %d/%d significant CR genes.\n", sum(results$significant), nrow(results)))
