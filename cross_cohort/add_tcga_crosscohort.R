cat("=== Add TCGA to Cross-Cohort Analysis (5 cohorts) ===\n\n")

# 1. Build TCGA cor data frame from user input
tcga_r <- c(HDAC1=-0.055,HDAC2=-0.259,HDAC3=0.106,HDAC5=-0.204,HDAC6=-0.240,HDAC7=-0.299,
            HDAC8=-0.305,HDAC9=-0.133,HDAC10=-0.015,HDAC11=0.195,CREBBP=-0.027,EP300=-0.012,
            GTF3C1=0.215,KAT2A=-0.207,KAT2B=0.292,KAT5=-0.082,KAT6A=-0.196,KAT6B=-0.322,
            KAT7=-0.495,KAT8=-0.274,CLOCK=0.032,INO80=-0.165,RUVBL1=-0.255,RUVBL2=-0.124,
            ACTR5=0.130,ACTR8=-0.270)
tcga_p <- c(0.646,0.028,0.376,0.085,0.042,0.011,0.009,0.264,0.901,0.100,
            0.823,0.923,0.070,0.081,0.013,0.491,0.099,0.006,1.2e-5,0.020,
            0.792,0.166,0.030,0.300,0.278,0.022)
cor_tcga <- data.frame(gene=names(tcga_r), r=as.numeric(tcga_r), p=as.numeric(tcga_p), stringsAsFactors=FALSE)
cat(sprintf("TCGA: %d/%d (%.0f%%) p<0.05, binom p=%.2e\n\n",
    sum(tcga_p<0.05), length(tcga_p), 100*sum(tcga_p<0.05)/length(tcga_p),
    binom.test(sum(tcga_p<0.05), length(tcga_p), 0.05, alternative="greater")$p.value))
saveRDS(cor_tcga, "data/results/cor_tcga.rds")

# 2. Load other 4 cohorts & merge
cor_sch       <- readRDS("data/results/cor_sch.rds")
cor_gse53622  <- readRDS("data/results/cor_gse53622.rds")
cor_gse44021  <- readRDS("data/results/cor_gse44021.rds")
cor_gse130078 <- readRDS("data/results/cor_gse130078.rds")

master <- merge(cor_sch[,c("gene","r","p")], cor_gse53622[,c("gene","r","p")],
                by="gene", all=TRUE, suffixes=c("_SCH","_GSE53622"))
master <- merge(master, cor_gse44021[,c("gene","r","p")], by="gene", all=TRUE)
colnames(master)[(ncol(master)-1):ncol(master)] <- c("r_GSE44021","p_GSE44021")
master <- merge(master, cor_gse130078[,c("gene","r","p")], by="gene", all=TRUE)
colnames(master)[(ncol(master)-1):ncol(master)] <- c("r_GSE130078","p_GSE130078")
master <- merge(master, cor_tcga[,c("gene","r","p")], by="gene", all=TRUE)
colnames(master)[(ncol(master)-1):ncol(master)] <- c("r_TCGA","p_TCGA")

cat(sprintf("Master: %d genes x %d cohorts\n", nrow(master), 5))

# 3. 5-cohort Fisher meta-p
r_cols <- grep("^r_", colnames(master), value=TRUE)
p_cols <- grep("^p_", colnames(master), value=TRUE)

master$n_cohorts <- rowSums(!is.na(master[, r_cols]))
master$fisher_chi2 <- apply(master[, p_cols], 1, function(x) {
  ps <- as.numeric(x[!is.na(x)])
  if(length(ps) < 2) return(NA)
  -2 * sum(log(ps + 1e-16))
})
master$fisher_df   <- master$n_cohorts * 2
master$fisher_p    <- pchisq(master$fisher_chi2, df=master$fisher_df, lower.tail=FALSE)

cat(sprintf("Fisher p < 1e-10: %d genes\n", sum(master$fisher_p < 1e-10, na.rm=TRUE)))
cat(sprintf("Fisher p < 1e-05: %d genes\n\n", sum(master$fisher_p < 1e-5, na.rm=TRUE)))

# 4. Heatmap (5 cohorts)
library(pheatmap)
mat5 <- as.matrix(master[, r_cols])
colnames(mat5) <- c("SCH","GSE53622","GSE44021","GSE130078","TCGA")
sig5 <- as.matrix(master[, p_cols])
sig_sym <- matrix("", nrow(sig5), ncol(sig5))
sig_sym[sig5 < 0.05 & !is.na(sig5)] <- "*"

pdf("C:/Users/Administrator/Documents/CR-score/pipeline_clean_s1s6/figures/Fig3A_cross_cohort_heatmap_5.pdf", width=8, height=10)
pheatmap(mat5, cluster_rows=TRUE, cluster_cols=FALSE,
         color=colorRampPalette(c("#3366CC","white","#CC3333"))(100),
         breaks=seq(-0.7, 0.7, length.out=101),
         display_numbers=sig_sym, fontsize_number=16,
         fontsize_row=9, fontsize_col=12,
         main="CR Gene - Keratinization (5 Cohorts)",
         angle_col=0, cellwidth=38, cellheight=14)
dev.off()
cat("Heatmap: Fig3A_cross_cohort_heatmap_5.pdf\n")

# 5. Save
write.csv(master, "data/results/cross_cohort_consistency_5.csv", row.names=FALSE)
cat("CSV: cross_cohort_consistency_5.csv\n\n")
cat("Done.\n")
