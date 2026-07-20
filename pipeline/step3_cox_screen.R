cat("==============================================================\n")
cat("=== Step 3: Univariate Cox Regression on CR Categories ===\n")
cat("=== Paper reproduction: identify prognostic categories ===\n")
cat("==============================================================\n\n")

library(survival)

# ---- 1. Load data ----
s1 <- readRDS("data/results/step1_clean_sch.rds")
s2 <- readRDS("data/results/step2_clean_ssgsea.rds")  # 15 cats x 155 samples

status    <- s1$status
surv_time <- s1$surv_time

# Filter to samples with valid survival data
ok <- !is.na(status) & !is.na(surv_time) & surv_time > 0
status    <- status[ok]
surv_time <- surv_time[ok]
ssgsea    <- s2[, ok, drop=FALSE]

cat(sprintf("[1/3] Usable samples: %d  Events: %d  Censored: %d\n\n",
            sum(ok), sum(status==1), sum(status==0)))

# ---- 2. Z-score then univariate Cox ----
cat("[2/3] Z-scoring categories, then univariate Cox\n\n")

# Z-score each category across samples
ssgsea_z <- t(apply(ssgsea, 1, scale))
colnames(ssgsea_z) <- colnames(ssgsea)

n_cats <- nrow(ssgsea_z)
cox_results <- data.frame(
  Category = character(n_cats),
  HR       = numeric(n_cats),
  CI_low   = numeric(n_cats),
  CI_high  = numeric(n_cats),
  pvalue   = numeric(n_cats),
  stringsAsFactors = FALSE
)

for(i in 1:n_cats) {
  fit <- coxph(Surv(surv_time, status) ~ ssgsea_z[i, ])
  s   <- summary(fit)
  cox_results$Category[i]  <- rownames(ssgsea_z)[i]
  cox_results$HR[i]        <- s$coefficients[1, "exp(coef)"]
  cox_results$CI_low[i]    <- s$conf.int[1, "lower .95"]
  cox_results$CI_high[i]   <- s$conf.int[1, "upper .95"]
  cox_results$pvalue[i]    <- s$coefficients[1, "Pr(>|z|)"]
}

cox_results <- cox_results[order(cox_results$pvalue), ]
rownames(cox_results) <- NULL

# Report
cat(sprintf("  %-12s  %7s  %7s  %7s  %7s\n",
            "Category", "HR", "CI_low", "CI_high", "p-value"))
cat("  ------------  -------  -------  -------  -------\n")
for(i in 1:nrow(cox_results)) {
  cat(sprintf("  %-12s  %7.3f  %7.3f  %7.3f  %7.4f\n",
      cox_results$Category[i], cox_results$HR[i],
      cox_results$CI_low[i], cox_results$CI_high[i],
      cox_results$pvalue[i]))
}

# Top 3
top3 <- cox_results$Category[1:3]
cat(sprintf("\n  >>> Top 3 prognostic categories: %s, %s, %s\n",
            top3[1], top3[2], top3[3]))
cat(sprintf("  >>> p-values: %.4f, %.4f, %.4f\n",
            cox_results$pvalue[1], cox_results$pvalue[2],
            cox_results$pvalue[3]))

# ---- 3. Count genes in top categories and save ----
cat("\n[3/3] Genes in top 3 categories\n")

# Build gene set definitions (same as step2)
gene_sets <- list()
gene_sets$HDAC <- paste0("HDAC", 1:11)
gene_sets$HDM  <- c("KDM1A","KDM1B","KDM2A","KDM2B","KDM3A","KDM3B",
  "KDM4A","KDM4B","KDM4C","KDM4D","KDM4E","KDM5A","KDM5B","KDM5C",
  "KDM5D","KDM6A","KDM6B","KDM7A","KDM8","JMJD1C","PHF2","PHF8",
  "RIOX1","RIOX2","UTY")
gene_sets$HAT  <- c("CREBBP","EP300","GTF3C1","KAT2A","KAT2B","KAT5",
  "KAT6A","KAT6B","KAT7","KAT8","CLOCK")
gene_sets$HMT  <- c("ASH1L","ASH2L","DOT1L","EZH2","NSD2","PRMT5",
  "SMYD3","SUV39H1","SUV39H2","MEN1","NSD3","SETD1A","SETD1B",
  "SETD2","SETD7","SETDB2","SMYD2","SUZ12","KMT2C","KMT2E",
  "PRDM2","KMT5A","RBBP5","KMT5B","WDR5","KMT2B")
gene_sets$INO80 <- c("INO80","RUVBL1","RUVBL2","ACTR5","ACTR8")

expr <- s1$expr_full
cluster_genes <- character(0)
for(cat in top3) {
  if(cat %in% names(gene_sets)) {
    g <- intersect(gene_sets[[cat]], rownames(expr))
    cluster_genes <- c(cluster_genes, g)
    cat(sprintf("  %-12s: %d genes defined, %d in expression\n",
                cat, length(gene_sets[[cat]]), length(g)))
  }
}
cluster_genes <- unique(cluster_genes)
cat(sprintf("\n  Total unique genes for clustering: %d\n", length(cluster_genes)))

# Save
out <- list(
  cox       = cox_results,
  top3      = top3,
  ssgsea_z  = ssgsea_z,
  cluster_genes = cluster_genes
)
saveRDS(out, "data/results/step3_clean_cox.rds")

cat("\n==============================================================\n")
cat("Step 3 COMPLETE. Saved: data/results/step3_clean_cox.rds\n")
cat("==============================================================\n")
