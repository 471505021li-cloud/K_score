# ============================================================
# Fig2: GO-BP enrichment of K=2 DEGs (36 genes)
# clusterProfiler + Nature palette + svglite
# R 4.6.0 | 2026-06-13
# ============================================================
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(svglite)
})
setwd("C:/Users/Administrator/Documents/CR-score")
dir.create("pipeline_clean_s1s6/figures_v3", showWarnings=FALSE, recursive=TRUE)

NBL <- "#0F4D92"; NRD <- "#B64342"; NDK <- "#333333"; NGY <- "#767676"

# Load K=2 DEGs
deg_csv <- read.csv("pipeline_clean_s1s6/data/step5_clean_k2_degs.csv", row.names=1, stringsAsFactors=FALSE)
deg_genes <- deg_csv[["ID"]]
cat(sprintf("K=2 DEGs: %d genes\n  First 5: %s\n", length(deg_genes),
            paste(head(deg_genes, 5), collapse=", ")))

# GO-BP enrichment via clusterProfiler
ego <- enrichGO(gene          = deg_genes,
                OrgDb         = org.Hs.eg.db,
                keyType       = "SYMBOL",
                ont           = "BP",
                pAdjustMethod = "BH",
                pvalueCutoff  = 0.05,
                qvalueCutoff  = 0.2,
                minGSSize     = 5,
                maxGSSize     = 500)

cat(sprintf("GO-BP terms enriched: %d (p<0.05 BH)\n", nrow(ego@result)))
print(head(ego@result[, c("Description","Count","pvalue","p.adjust")], 10))

# If no enrichment at p<0.05, relax and show top terms
if (nrow(ego@result) < 5) {
  ego <- enrichGO(gene          = deg_genes,
                  OrgDb         = org.Hs.eg.db,
                  keyType       = "SYMBOL",
                  ont           = "BP",
                  pAdjustMethod = "BH",
                  pvalueCutoff  = 0.1,
                  qvalueCutoff  = 0.5,
                  minGSSize     = 3,
                  maxGSSize     = 500)
  cat(sprintf("Relaxed: %d terms (p<0.1 BH)\n", nrow(ego@result)))
}

# Top 15 terms for plot
enrich_top <- head(ego@result[order(ego@result$pvalue), ], 15)
enrich_top$neg_log_p <- -log10(enrich_top$pvalue)
enrich_top$Description <- factor(enrich_top$Description, levels=rev(enrich_top$Description))
enrich_top$sig <- enrich_top$p.adjust < 0.05

# Plot: horizontal bar
p <- ggplot(enrich_top, aes(x=neg_log_p, y=Description, fill=sig)) +
  geom_bar(stat="identity", width=0.7) +
  geom_text(aes(label=paste0("n=", Count)), hjust=-0.15, size=3, color=NDK) +
  scale_fill_manual(values=c("TRUE"=NRD, "FALSE"=NGY), guide="none") +
  labs(x=expression(-log[10](P)), y="",
       title="GO Biological Process: K=2 DEGs Enrichment",
       subtitle=sprintf("%d K=2 DEGs | %d enriched GO-BP terms (BH<0.05)",
                        length(deg_genes), sum(enrich_top$sig))) +
  expand_limits(x=max(enrich_top$neg_log_p) * 1.3) +
  theme_minimal(base_size=9) +
  theme(plot.title=element_text(color=NDK, face="bold", size=10),
        plot.subtitle=element_text(color=NGY, size=8),
        axis.text.y=element_text(size=8),
        panel.grid.minor=element_blank(),
        panel.grid.major.y=element_blank())

# Save
svglite("pipeline_clean_s1s6/figures_v3/Fig2_GO_enrichment.svg", width=9, height=5.5)
print(p)
dev.off()

png("pipeline_clean_s1s6/figures_v3/Fig2_GO_enrichment.png", width=9, height=5.5, units="in", res=300)
print(p)
dev.off()

# Save enrichment table
write.csv(ego@result, "pipeline_clean_s1s6/data/k2_degs_GO_enrichment.csv", row.names=FALSE)

cat(sprintf("\nDone: Fig2_GO_enrichment.svg + png + CSV (%d terms)\n", nrow(enrich_top)))
