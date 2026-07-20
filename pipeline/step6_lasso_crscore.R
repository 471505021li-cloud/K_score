cat("==============================================================\n")
cat("=== Step 6: LASSO-Cox CR-Score Construction ===\n")
cat("==============================================================\n\n")

library(survival)
library(glmnet)

# ---- 1. Load ----
s1 <- readRDS("data/results/step1_clean_sch.rds")

# Read DEG gene names from CSV (RDS corrupted the data.frame)
deg_csv <- read.csv("data/results/step5_clean_k2_degs.csv", stringsAsFactors=FALSE)
deg_genes <- deg_csv[["ID"]]

expr   <- s1$expr_full
status <- s1$status
time   <- s1$surv_time

ok <- !is.na(status) & !is.na(time) & time > 0
status <- status[ok]; time <- time[ok]; expr <- expr[, ok, drop=FALSE]

cat(sprintf("[1/4] SCH: %d samples, %d events\n", sum(ok), sum(status==1)))
cat(sprintf("      DEGs from step5: %d\n", length(deg_genes)))

# ---- 2. Cox pre-filter (p < 0.15) ----
cat("\n[2/4] Cox pre-filter (p < 0.15)\n")

cox_p <- numeric(length(deg_genes))
names(cox_p) <- deg_genes

for(i in seq_along(deg_genes)) {
  g <- deg_genes[i]
  x <- as.numeric(expr[g, ])
  if(sum(!is.na(x)) < 10) { cox_p[i] <- NA; next }
  f <- tryCatch(coxph(Surv(time, status) ~ x), error=function(e) NULL)
  if(is.null(f)) { cox_p[i] <- NA; next }
  cox_p[i] <- summary(f)$coefficients[1, "Pr(>|z|)"]
}

cand <- names(sort(cox_p[cox_p < 0.15 & !is.na(cox_p)]))
cat(sprintf("      Passed: %d / %d\n", length(cand), length(deg_genes)))

if(length(cand) == 0) stop("No DEGs pass Cox filter. Cannot build model.")

# ---- 3. LASSO ----
cat(sprintf("\n[3/4] LASSO-Cox (alpha=1, 10-fold CV, %d genes)\n", length(cand)))
X <- t(expr[cand, , drop=FALSE])
Surv_obj <- Surv(time, status)

set.seed(123)
cv_fit <- cv.glmnet(X, Surv_obj, family="cox", alpha=1, nfolds=10)

coef_min <- as.matrix(coef(cv_fit, s="lambda.min"))
coef_1se <- as.matrix(coef(cv_fit, s="lambda.1se"))
sel_min <- rownames(coef_min)[coef_min[,1] != 0]
sel_1se <- rownames(coef_1se)[coef_1se[,1] != 0]

cat(sprintf("      lambda.min: %d genes  lambda.1se: %d genes\n",
            length(sel_min), length(sel_1se)))

if(length(sel_min) > 0) {
final_genes <- sel_min
final_coef  <- setNames(as.numeric(coef_min[sel_min, 1]), sel_min)
} else {
final_genes <- sel_1se
final_coef  <- setNames(as.numeric(coef_1se[sel_1se, 1]), sel_1se)
}

cat(sprintf("\n      === CR-Score (%d genes) ===\n\n", length(final_genes)))
for(g in final_genes) {
  cat(sprintf("      %+.6f * %s\n", final_coef[g], g))
}

# ---- 4. CR-Score + KM on SCH ----
cat("\n[4/4] CR-Score + KM\n")
cr_score <- colSums(final_coef * expr[final_genes, , drop=FALSE])
cutoff <- median(cr_score)
group <- ifelse(cr_score > cutoff, "High", "Low")
sd <- survdiff(Surv(time, status) ~ group)
p_km <- 1 - pchisq(sd$chisq, df=1)

cat(sprintf("      Range: [%.4f, %.4f]\n", min(cr_score), max(cr_score)))
cat(sprintf("      High: %d  Low: %d  KM p=%.4f\n",
            sum(group=="High"), sum(group=="Low"), p_km))

# Save
out <- list(cr_score=cr_score, genes=final_genes, coef=final_coef,
            cv_fit=cv_fit, cutoff=cutoff, group=group, p_km=p_km,
            cox_pvals=cox_p, cand_genes=cand)
saveRDS(out, "data/results/step6_clean_crscore.rds")

cat("\n## CR-Score Formula\n", file="data/results/step6_clean_formula.txt")
cat(sprintf("CR-Score = sum(coef_i * expr_i) for %d genes\n", length(final_genes)),
    file="data/results/step6_clean_formula.txt", append=TRUE)
for(g in final_genes) {
  cat(sprintf("  %+.6f * %s\n", final_coef[g], g),
      file="data/results/step6_clean_formula.txt", append=TRUE)
}

cat("\n==============================================================\n")
cat(sprintf("Step 6 COMPLETE. %d genes, SCH KM p=%.4f\n",
            length(final_genes), p_km))
cat("==============================================================\n")
