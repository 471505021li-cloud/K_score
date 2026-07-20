cat("==============================================================\n")
cat("=== Step 5b: DEG Analysis - K=2 (CR-active vs CR-silent) ===\n")
cat("==============================================================\n\n")

library(limma)

s1 <- readRDS("data/results/step1_clean_sch.rds")
s4 <- readRDS("data/results/step4_clean_clusters.rds")

expr      <- s1$expr_full
status    <- s1$status
surv_time <- s1$surv_time

# K=2 clusters: CR-active 59 / CR-silent 93
cls_k2 <- s4$consensus[[2]][["consensusClass"]]
cat(sprintf("[1/4] K=2: CR-active=%d  CR-silent=%d\n",
            sum(cls_k2==1), sum(cls_k2==2)))

# Design
group <- factor(ifelse(cls_k2==1, "Active", "Silent"),
                levels=c("Silent","Active"))
design <- model.matrix(~ group)

# limma
cat("\n[2/4] Running limma (Active vs Silent)\n")
fit <- lmFit(expr[, names(cls_k2)], design)
fit <- eBayes(fit)
deg <- topTable(fit, coef="groupActive", number=Inf, adjust.method="BH")

cat(sprintf("      adj.P<0.05: %d\n", sum(deg$adj.P.Val < 0.05)))
cat(sprintf("      adj.P<0.05 & abs(logFC)>1: %d\n",
            sum(deg$adj.P.Val < 0.05 & abs(deg$logFC) > 1)))

# Filter
cat("\n[3/4] Filtering DEGs\n")
deg_sig <- deg[deg$adj.P.Val < 0.05 & abs(deg$logFC) > 1, ]
deg_sig <- deg_sig[order(deg_sig$adj.P.Val), ]

cat(sprintf("      DEGs: %d  Up: %d  Down: %d\n",
            nrow(deg_sig), sum(deg_sig$logFC>0), sum(deg_sig$logFC<0)))

cat("\n  Top 20:\n")
cat(sprintf("  %-15s %8s %10s\n", "Gene", "logFC", "adj.P.Val"))
for(i in 1:min(20,nrow(deg_sig))) {
  cat(sprintf("  %-15s %8.3f %10.2e\n",
      rownames(deg_sig)[i], deg_sig$logFC[i], deg_sig$adj.P.Val[i]))
}

# ---- Save ----
cat("\n[4/4] Saving\n")
deg_genes <- rownames(deg_sig)
saveRDS(list(deg_all=deg, deg_sig=deg_sig, deg_genes=deg_genes),
        "data/results/step5_clean_k2_deg.rds")
write.csv(deg_sig, "data/results/step5_clean_k2_degs.csv", row.names=TRUE)

cat("==============================================================\n")
cat(sprintf("Step 5b COMPLETE. DEGs: %d (saved as deg_genes vector)\n", length(deg_genes)))
cat("==============================================================\n")
