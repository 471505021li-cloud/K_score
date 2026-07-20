cat("==============================================================\n")
cat("=== Step 4: Consensus Clustering (FIXED: all 155 samples) ===\n")
cat("=== ConsensusClusterPlus, spearman, 1000 reps, seed=123 ===\n")
cat("==============================================================\n\n")

library(ConsensusClusterPlus)
library(survival)

# ---- 1. Load ----
s1 <- readRDS("data/results/step1_clean_sch.rds")
s3 <- readRDS("data/results/step3_clean_cox.rds")

expr  <- s1$expr_full     # 35069 genes x 155 samples (ALL)
status <- s1$status
time   <- s1$surv_time
genes  <- s3$cluster_genes  # 27 genes

cat(sprintf("[1/5] 27 genes, 155 samples (all)\n"))

# ---- 2. Build expression matrix for ALL 155 ----
expr_27 <- expr[genes, ]
expr_z  <- t(scale(t(expr_27)))
cat(sprintf("[2/5] Z-scored: %d genes x %d samples range [%.2f, %.2f]\n",
            nrow(expr_z), ncol(expr_z), min(expr_z), max(expr_z)))

# ---- 3. Consensus clustering on ALL 155 ----
cat("\n[3/5] Consensus clustering (maxK=5, spearman, 1000 reps)\n")
out_dir <- "data/results/step4_consensus_clean"
dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)

set.seed(123)
t0 <- Sys.time()
cc <- ConsensusClusterPlus(expr_z, maxK=5, reps=1000, pItem=0.8,
                           clusterAlg="hc", distance="spearman",
                           plot="pdf", title=out_dir, seed=123)
cat(sprintf("      Done in %.0f sec\n", as.numeric(difftime(Sys.time(), t0, units="secs"))))

# ---- 4. KM on survival-usable subset ----
cat("\n[4/5] KM on survival-usable subset\n")
surv_ok <- !is.na(status) & !is.na(time) & time > 0
cat(sprintf("      Survival-usable: %d / %d\n", sum(surv_ok), ncol(expr_z)))

for(k in 2:5) {
  cls_all  <- cc[[k]][["consensusClass"]]
  cls_surv <- cls_all[surv_ok]
  sizes    <- table(cls_surv)
  sd       <- survdiff(Surv(time[surv_ok], status[surv_ok]) ~ factor(cls_surv))
  p        <- round(1 - pchisq(sd$chisq, df=k-1), 4)
  cat(sprintf("  K=%d: sizes=%s p=%s\n", k, paste(sizes, collapse="/"), format(p, digits=4)))
}

# CR-active vs CR-silent from K=2
cls_k2 <- cc[[2]][["consensusClass"]]
m1 <- mean(expr_z[, cls_k2 == 1])
m2 <- mean(expr_z[, cls_k2 == 2])
if(m1 > m2) {
  cr_active <- names(cls_k2)[cls_k2 == 1]
  cr_silent <- names(cls_k2)[cls_k2 == 2]
} else {
  cr_active <- names(cls_k2)[cls_k2 == 2]
  cr_silent <- names(cls_k2)[cls_k2 == 1]
}
cat(sprintf("\n  K=2: CR-active=%d  CR-silent=%d\n", length(cr_active), length(cr_silent)))

best_k <- which.min(sapply(2:5, function(k) {
  cls <- cc[[k]][["consensusClass"]][surv_ok]
  sd <- survdiff(Surv(time[surv_ok], status[surv_ok]) ~ factor(cls))
  1 - pchisq(sd$chisq, df=k-1)
})) + 1
cat(sprintf("  Best K = %d\n", best_k))

# ---- 5. Save ----
cat("\n[5/5] Saving\n")
out <- list(
  genes         = genes,
  expr_z        = expr_z,
  consensus     = cc,
  clusters_k2   = cls_k2,
  cr_active     = cr_active,
  cr_silent     = cr_silent,
  status        = status,
  surv_time     = time,
  surv_ok       = surv_ok,
  best_k        = best_k,
  n_all         = ncol(expr_z),
  n_surv        = sum(surv_ok)
)
saveRDS(out, "data/results/step4_clean_clusters.rds")

cat("==============================================================\n")
cat("Step 4 COMPLETE (155-sample clustering).\n")
cat("==============================================================\n")
