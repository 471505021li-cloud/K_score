cat("==============================================================\n")
cat("=== Step 5: DEG Analysis - K=3 Extreme (C1 vs C3) ===\n")
cat("=== limma: abs(logFC) > 1, adj.P < 0.05, all genes ===\n")
cat("==============================================================\n\n")

library(limma)
library(survival)

# ---- 1. Load data ----
s1 <- readRDS("data/results/step1_clean_sch.rds")
s4 <- readRDS("data/results/step4_clean_clusters.rds")

expr      <- s1$expr_full       # 35069 genes x 152 samples, log2(TPM+1)
status    <- s1$status
surv_time <- s1$surv_time

# K=3 clusters
cls_k3 <- s4$consensus[[3]][["consensusClass"]]
cat(sprintf("[1/5] K=3 clusters: %s\n", paste(table(cls_k3), collapse=" / ")))

# Identify extremes by expression mean
expr_z <- s4$expr_z
means <- sapply(1:3, function(c) mean(expr_z[, cls_k3 == c]))
cat(sprintf("      Mean expr (Z): C1=%.3f  C2=%.3f  C3=%.3f\n",
            means[1], means[2], means[3]))

c1_samples <- names(cls_k3)[cls_k3 == 1]
c3_samples <- names(cls_k3)[cls_k3 == 3]
cat(sprintf("      Extreme groups: C1=%d  C3=%d  (total %d)\n",
            length(c1_samples), length(c3_samples),
            length(c1_samples) + length(c3_samples)))

# ---- 2. Build design matrix ----
cat("\n[2/5] Building limma design\n")
all_samples <- c(c1_samples, c3_samples)
group <- factor(c(rep("C1", length(c1_samples)), rep("C3", length(c3_samples))),
                levels=c("C1","C3"))
design <- model.matrix(~ group)

# ---- 3. limma DEG ----
cat("\n[3/5] Running limma\n")
expr_sub <- expr[, all_samples, drop=FALSE]

fit <- lmFit(expr_sub, design)
fit <- eBayes(fit)
deg <- topTable(fit, coef="groupC3", number=Inf, adjust.method="BH")

cat(sprintf("      Genes tested: %d\n", nrow(deg)))
cat(sprintf("      DEGs adj.P<0.05: %d\n", sum(deg$adj.P.Val < 0.05)))
cat(sprintf("      DEGs adj.P<0.05 & abs(logFC)>1: %d\n",
            sum(deg$adj.P.Val < 0.05 & abs(deg$logFC) > 1)))

# ---- 4. Filter DEGs ----
cat("\n[4/5] Filtering DEGs\n")
deg_sig <- deg[deg$adj.P.Val < 0.05 & abs(deg$logFC) > 1, ]
deg_sig <- deg_sig[order(deg_sig$adj.P.Val), ]

cat(sprintf("      DEGs kept: %d\n", nrow(deg_sig)))
cat(sprintf("      Up in C3: %d  Down in C3: %d\n",
            sum(deg_sig$logFC > 0), sum(deg_sig$logFC < 0)))

cat("\n  Top 20 DEGs:\n")
cat(sprintf("  %-15s %8s %10s %10s\n", "Gene", "logFC", "AveExpr", "adj.P.Val"))
for(i in 1:min(20, nrow(deg_sig))) {
  cat(sprintf("  %-15s %8.3f %10.3f %10.2e\n",
      rownames(deg_sig)[i], deg_sig$logFC[i],
      deg_sig$AveExpr[i], deg_sig$adj.P.Val[i]))
}

# ---- 5. Save ----
cat("\n[5/5] Saving\n")
out <- list(
  deg_all   = deg,
  deg_sig   = deg_sig,
  c1        = c1_samples,
  c3        = c3_samples,
  n_deg     = nrow(deg_sig),
  n_total   = nrow(deg)
)
saveRDS(out, "data/results/step5_clean_deg.rds")
write.csv(deg_sig, "data/results/step5_clean_degs.csv", row.names=TRUE)

cat("==============================================================\n")
cat(sprintf("Step 5 COMPLETE.\n"))
cat(sprintf("  rds: data/results/step5_clean_deg.rds\n"))
cat(sprintf("  csv: data/results/step5_clean_degs.csv\n"))
cat(sprintf("  DEGs: %d (abs(logFC)>1, adj.P<0.05)\n", nrow(deg_sig)))
cat("==============================================================\n")
