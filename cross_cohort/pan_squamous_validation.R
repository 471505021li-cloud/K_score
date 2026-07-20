cat("=== Pan-Squamous CR-Keratinization: 8-Cohort Validation ===\n\n")
library(pheatmap)

# --- Step 1: Build cor data frames from provided values ---

make_cor <- function(name, r_vals, p_vals) {
  genes <- c("HDAC1","HDAC2","HDAC3","HDAC5","HDAC6","HDAC7","HDAC8","HDAC9","HDAC10","HDAC11",
             "CREBBP","EP300","GTF3C1","KAT2A","KAT2B","KAT5","KAT6A","KAT6B","KAT7","KAT8","CLOCK",
             "INO80","RUVBL1","RUVBL2","ACTR5","ACTR8")
  df <- data.frame(gene=genes, r=r_vals, p=p_vals, stringsAsFactors=FALSE)
  n_sig <- sum(p_vals < 0.05)
  cat(sprintf("%-12s %d/%d (%.0f%%) p<0.05, binom p=%.2e\n",
      name, n_sig, length(p_vals), 100*n_sig/length(p_vals),
      binom.test(n_sig, length(p_vals), 0.05, alternative="greater")$p.value))
  df
}

cor_hnsc <- make_cor("HNSC",
  c(-0.019,-0.309,0.080,-0.046,-0.305,-0.084,-0.120,-0.117,-0.148,-0.010,
    -0.219,-0.130,0.311,-0.173,0.317,0.068,-0.217,-0.292,-0.372,-0.248,0.093,
    -0.216,-0.159,0.031,0.091,-0.039),
  c(0.666,1e-4,0.069,0.300,1e-4,0.058,0.006,0.008,0.001,0.818,
    1e-4,0.003,1e-4,1e-4,1e-4,0.121,1e-4,1e-4,1e-4,1e-4,0.036,
    1e-4,3e-4,0.482,0.040,0.376))

cor_cesc <- make_cor("CESC",
  c(0.105,-0.123,0.186,0.043,-0.257,-0.138,-0.047,-0.253,-0.060,-0.080,
    -0.064,-0.017,0.166,-0.140,0.080,0.009,-0.008,-0.189,-0.190,-0.231,0.077,
    0.084,0.047,-0.070,-0.016,-0.156),
  c(0.072,0.035,0.0013,0.464,1e-4,0.018,0.421,1e-4,0.307,0.172,
    0.275,0.778,0.0042,0.016,0.172,0.872,0.895,0.0011,0.0011,1e-4,0.189,
    0.153,0.419,0.232,0.787,0.0072))

cor_lusc <- make_cor("LUSC",
  c(0.151,-0.127,0.072,-0.039,-0.147,-0.068,-0.102,-0.061,0.046,0.160,
    0.005,0.052,0.035,-0.075,-0.029,0.019,-0.080,-0.100,-0.203,-0.099,0.006,
    0.046,-0.040,0.003,0.001,-0.048),
  c(0.0008,0.0052,0.112,0.389,0.0011,0.135,0.025,0.182,0.312,0.0004,
    0.911,0.251,0.440,0.098,0.530,0.678,0.080,0.028,1e-4,0.030,0.904,
    0.308,0.380,0.943,0.986,0.289))

saveRDS(cor_hnsc, "data/cor_hnsc.rds")
saveRDS(cor_cesc, "data/cor_cesc.rds")
saveRDS(cor_lusc, "data/cor_lusc.rds")

# --- Step 2: Load existing 5 cohorts & merge ---
cor_sch       <- readRDS("data/cor_sch.rds")
cor_gse53622  <- readRDS("data/cor_gse53622.rds")
cor_gse44021  <- readRDS("data/cor_gse44021.rds")
cor_gse130078 <- readRDS("data/cor_gse130078.rds")
cor_tcga      <- readRDS("data/cor_tcga.rds")

master <- merge(cor_sch[,c("gene","r","p")], cor_gse53622[,c("gene","r","p")],
                by="gene", all=TRUE, suffixes=c("_SCH","_GSE53622"))
merge_add <- function(m, df, label) {
  m <- merge(m, df[,c("gene","r","p")], by="gene", all=TRUE)
  nc <- ncol(m)
  colnames(m)[(nc-1):nc] <- paste0(c("r_","p_"), label)
  m
}
master <- merge_add(master, cor_gse44021, "GSE44021")
master <- merge_add(master, cor_gse130078, "GSE130078")
master <- merge_add(master, cor_tcga, "TCGA")
master <- merge_add(master, cor_hnsc, "HNSC")
master <- merge_add(master, cor_cesc, "CESC")
master <- merge_add(master, cor_lusc, "LUSC")

cat(sprintf("\nMaster: %d genes x %d cohorts\n", nrow(master), 8))

# --- Step 3: Fisher meta-p (8 cohorts) ---
r_cols <- grep("^r_", colnames(master), value=TRUE)
p_cols <- grep("^p_", colnames(master), value=TRUE)

master$n_cohorts <- rowSums(!is.na(master[, r_cols]))
master$fisher_chi2 <- apply(master[, p_cols], 1, function(x) {
  ps <- as.numeric(x[!is.na(x)])
  if(length(ps) < 2) return(NA)
  -2 * sum(log(ps + 1e-16))
})
master$fisher_df <- master$n_cohorts * 2
master$fisher_p  <- pchisq(master$fisher_chi2, df=master$fisher_df, lower.tail=FALSE)

cat(sprintf("Fisher p < 1e-20: %d genes\n", sum(master$fisher_p < 1e-20, na.rm=TRUE)))
cat(sprintf("Fisher p < 1e-10: %d genes\n", sum(master$fisher_p < 1e-10, na.rm=TRUE)))
cat(sprintf("Fisher p < 1e-05: %d genes\n", sum(master$fisher_p < 1e-5, na.rm=TRUE)))

# --- Step 4: 8-cohort heatmap ---
mat8 <- as.matrix(master[, r_cols])
colnames(mat8) <- c("SCH","GSE53622","GSE44021","GSE130078","TCGA","HNSC","CESC","LUSC")
sig8 <- as.matrix(master[, p_cols])
sig_sym <- matrix("", nrow(sig8), ncol(sig8))
sig_sym[sig8 < 0.05 & !is.na(sig8)] <- "*"

pdf("C:/Users/Administrator/Documents/CR-score/pipeline_clean_s1s6/figures/Fig3A_8cohort_heatmap.pdf", width=9, height=10)
pheatmap(mat8, cluster_rows=TRUE, cluster_cols=FALSE,
         color=colorRampPalette(c("#3366CC","white","#CC3333"))(100),
         breaks=seq(-0.6, 0.6, length.out=101),
         display_numbers=sig_sym, fontsize_number=14,
         fontsize_row=9, fontsize_col=10,
         main="CR Gene - Keratinization (8 Cohorts)",
         angle_col=45, cellwidth=30, cellheight=14)
dev.off()
cat("Heatmap: Fig3A_8cohort_heatmap.pdf\n")

# --- Step 5: Save ---
write.csv(master, "data/cross_cohort_consistency_8.csv", row.names=FALSE)
cat("CSV: cross_cohort_consistency_8.csv\n")

# Summary table
cat(sprintf("\n%-12s %7s %3s %-10s %7s %7s\n", "Cohort","Cancer","N","Platform","Sig","Binom p"))
cat(rep("-",60),"\n")
summaries <- list(
  SCH=c(152,"ESCC","RNA-seq",11,26),
  TCGA=c(72,"ESCC","RNA-seq",10,26),
  GSE53622=c(60,"ESCC","Microarray",18,25),
  GSE44021=c(113,"ESCC","Microarray",12,14),
  GSE130078=c(23,"ESCC","RNA-seq",10,26),
  HNSC=c(515,"HNSCC","RNA-seq",18,26),
  CESC=c(294,"Cervical","RNA-seq",11,26),
  LUSC=c(484,"Lung SCC","RNA-seq",8,26)
)
for(nm in names(summaries)) {
  s <- summaries[[nm]]
  bt <- binom.test(as.numeric(s[4]), as.numeric(s[5]), 0.05, alternative="greater")$p.value
  cat(sprintf("%-12s %7s %3s %-10s %2d/%-2d (%.0f%%) %.1e\n",
      nm, s[2], s[1], s[3], as.numeric(s[4]), as.numeric(s[5]),
      100*as.numeric(s[4])/as.numeric(s[5]), bt))
}

cat("\nDone.\n")
