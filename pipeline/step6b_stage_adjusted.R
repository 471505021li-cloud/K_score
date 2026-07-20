cat("=== Step 6b: Stage-Adjusted Cox -> LASSO ===\n\n")
library(survival)
library(glmnet)

s1 <- readRDS("data/results/step1_clean_sch.rds")
expr   <- s1$expr_full
status <- s1$status; time <- s1$surv_time

# Clinical stage
clin <- read.table("data/prepared/SCH_clinical_clean.tsv", header=TRUE, sep="\t", row.names=1, fill=TRUE, check.names=FALSE)
stage_map <- c("1"="I","2"="II","I"="I","II"="II","III"="III","IV"="IV")
stage_num <- as.numeric(factor(stage_map[clin[["TNM"]]], levels=c("I","II","III","IV")))

# Filter
surv_ok <- !is.na(status) & !is.na(time) & time > 0 & !is.na(stage_num)
os_time <- time[surv_ok]; os_status <- status[surv_ok]
z_stage <- stage_num[surv_ok]
cat(sprintf("Usable: %d events=%d\n\n", sum(surv_ok), sum(os_status==1)))

# DEGs from CSV
deg_csv <- read.csv("data/results/step5_clean_k2_degs.csv", stringsAsFactors=FALSE)
deg_genes <- deg_csv[["ID"]]
cat(sprintf("DEGs: %d\n", length(deg_genes)))

# Check gene availability
avail <- deg_genes[deg_genes %in% rownames(expr)]
if(length(avail) < length(deg_genes)) {
  cat(sprintf("WARNING: %d/%d genes NOT in expression matrix\n", length(deg_genes)-length(avail), length(deg_genes)))
  deg_genes <- avail
}
cat(sprintf("Available: %d\n\n", length(deg_genes)))

# Stage-adjusted Cox
cat("Running stage-adjusted Cox...\n")
adj_pvals <- numeric(length(deg_genes))
names(adj_pvals) <- deg_genes

for(i in seq_along(deg_genes)) {
  g <- deg_genes[i]
  x <- as.numeric(expr[g, surv_ok])
  if(sd(x, na.rm=TRUE) < 1e-6) { adj_pvals[i] <- NA; next }
  fit <- tryCatch(coxph(Surv(os_time, os_status) ~ x + z_stage), error=function(e) NULL)
  if(is.null(fit)) { adj_pvals[i] <- NA; next }
  adj_pvals[i] <- summary(fit)$coefficients["x", "Pr(>|z|)"]
}

# Report p<0.05
cand05 <- names(sort(adj_pvals[adj_pvals < 0.05 & !is.na(adj_pvals)]))
cat(sprintf("\np<0.05: %d genes\n", length(cand05)))
if(length(cand05)>0) for(g in cand05) cat(sprintf("  %-15s p=%.4f\n", g, adj_pvals[g]))

# p<0.10
cand10 <- names(sort(adj_pvals[adj_pvals < 0.10 & !is.na(adj_pvals)]))
cat(sprintf("p<0.10: %d genes\n", length(cand10)))
if(length(cand10)>0) for(g in cand10) cat(sprintf("  %-15s p=%.4f\n", g, adj_pvals[g]))

# p<0.15
cand15 <- names(sort(adj_pvals[adj_pvals < 0.15 & !is.na(adj_pvals)]))
cat(sprintf("p<0.15: %d genes: %s\n", length(cand15), paste(cand15, collapse=", ")))

# Show full list
cat("\n=== Full stage-adjusted p-values ===\n")
for(i in order(adj_pvals)) if(!is.na(adj_pvals[i])) cat(sprintf("  %-15s p=%.4f\n", names(adj_pvals)[i], adj_pvals[i]))
