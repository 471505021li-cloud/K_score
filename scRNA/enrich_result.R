suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
})
setwd("C:/Users/Administrator/Documents/CR-score")

deg_csv <- read.csv("pipeline_clean_s1s6/data/step5_clean_k2_degs.csv", row.names=1, stringsAsFactors=FALSE)
deg_genes <- deg_csv[["ID"]]
cat(sprintf("Input: %d K=2 DEGs from ConsensusCluster K=2, limma adj.P<0.05 & |logFC|>1\n", length(deg_genes)))
cat(sprintf("Genes: %s\n\n", paste(deg_genes, collapse=", ")))

ego <- enrichGO(gene          = deg_genes,
                OrgDb         = org.Hs.eg.db,
                keyType       = "SYMBOL",
                ont           = "BP",
                pAdjustMethod = "BH",
                pvalueCutoff  = 0.05,
                qvalueCutoff  = 0.2,
                minGSSize     = 5,
                maxGSSize     = 500)

cat(sprintf("GO-BP result: %d terms with BH<0.05\n", sum(ego@result$p.adjust < 0.05)))

# If too few, relax to 0.1
if (sum(ego@result$p.adjust < 0.05) < 3) {
  ego <- enrichGO(gene          = deg_genes,
                  OrgDb         = org.Hs.eg.db,
                  keyType       = "SYMBOL",
                  ont           = "BP",
                  pAdjustMethod = "BH",
                  pvalueCutoff  = 0.1,
                  qvalueCutoff  = 0.5,
                  minGSSize     = 5,
                  maxGSSize     = 500)
  cat(sprintf("Relaxed (BH<0.1): %d terms\n", sum(ego@result$p.adjust < 0.1)))
}

# Print top 15
res <- ego@result[order(ego@result$pvalue), ]
cat(sprintf("\n=== Top %d Enriched GO-BP Terms ===\n", min(15, nrow(res))))
cat(sprintf("%-55s %5s %10s %10s\n", "Description", "Count", "P-value", "BH"))
cat(strrep("-", 85), "\n")
for (i in 1:min(15, nrow(res))) {
  cat(sprintf("%-55s %5d %10.2e %10.2e\n",
      substr(res$Description[i], 1, 55), res$Count[i], res$pvalue[i], res$p.adjust[i]))
}
cat(strrep("-", 85), "\n")
cat(sprintf("Total terms tested: %d | Total DEGs input: %d\n", nrow(res), length(deg_genes)))
