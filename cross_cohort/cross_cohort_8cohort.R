cat("=== 8-Cohort Fisher Meta-Analysis ===\n\n")
suppressPackageStartupMessages(library(pheatmap)); library(ggplot2)

# Load existing .rds files
cor_sch       <- readRDS("data/cor_sch.rds")
cor_tcga      <- readRDS("data/cor_tcga.rds")
cor_gse53622  <- readRDS("data/cor_gse53622.rds")
cor_gse44021  <- readRDS("data/cor_gse44021.rds")
cor_gse130078 <- readRDS("data/cor_gse130078.rds")
cor_hnsc      <- readRDS("data/cor_hnsc.rds")
cor_cesc      <- readRDS("data/cor_cesc.rds")
cor_lusc      <- readRDS("data/cor_lusc.rds")

for(nm in c("SCH","TCGA","GSE53622","GSE44021","GSE130078","HNSC","CESC","LUSC")) {
  df <- get(paste0("cor_", tolower(ifelse(nm=="TCGA","tcga",ifelse(nm=="GSE53622","gse53622",ifelse(nm=="GSE44021","gse44021",ifelse(nm=="GSE130078","gse130078",tolower(nm))))))))
  bt <- binom.test(sum(df$p<0.05,na.rm=T), sum(!is.na(df$p)), 0.05, alternative="greater")
  cat(sprintf("%-12s %d/%d (%.0f%%) binom p=%.2e\n",
      nm, sum(df$p<0.05,na.rm=T), sum(!is.na(df$p)),
      100*sum(df$p<0.05,na.rm=T)/sum(!is.na(df$p)), bt$p.value))
}

# Merge 8 cohorts
merge_add <- function(m, df, label) {
  m <- merge(m, df[,c("gene","r","p")], by="gene", all=TRUE)
  nc <- ncol(m)
  colnames(m)[(nc-1):nc] <- paste0(c("r_","p_"), label)
  m
}
master <- cor_sch[,c("gene","r","p")]
colnames(master)[2:3] <- c("r_SCH","p_SCH")
master <- merge_add(master, cor_tcga, "TCGA")
master <- merge_add(master, cor_gse53622, "GSE53622")
master <- merge_add(master, cor_gse44021, "GSE44021")
master <- merge_add(master, cor_gse130078, "GSE130078")
master <- merge_add(master, cor_hnsc, "HNSC")
master <- merge_add(master, cor_cesc, "CESC")
master <- merge_add(master, cor_lusc, "LUSC")

# Fisher meta
p_cols <- grep("^p_", colnames(master), value=TRUE)
master$n_cohorts <- rowSums(!is.na(master[, p_cols]))
master$fisher_chi2 <- apply(master[, p_cols], 1, function(x) {
  ps <- as.numeric(x[!is.na(x)])
  if(length(ps) < 2) return(NA)
  -2 * sum(log(pmax(ps, 1e-16)))
})
master$fisher_p <- pchisq(master$fisher_chi2, df=2*master$n_cohorts, lower.tail=FALSE)

cat(sprintf("\nFisher p<1e-10: %d  p<1e-5: %d\n",
    sum(master$fisher_p<1e-10,na.rm=T), sum(master$fisher_p<1e-5,na.rm=T)))

# Top 10
master <- master[order(master$fisher_p), ]
cat("\nTop 10:\n")
for(i in 1:min(10,nrow(master))) cat(sprintf("  %-10s p=%.1e n=%d/8\n", master$gene[i], master$fisher_p[i], master$n_cohorts[i]))

# Heatmap
r_cols <- grep("^r_", colnames(master), value=TRUE)
mat8 <- as.matrix(master[, r_cols]); colnames(mat8) <- sub("^r_","",r_cols)
sig8 <- as.matrix(master[, p_cols])
sig_sym <- matrix("", nrow(sig8), ncol(sig8))
sig_sym[sig8<0.05&!is.na(sig8)] <- "*"

pdf("figures/Fig3A_8cohort_heatmap.pdf", width=9, height=10)
pheatmap(mat8, cluster_rows=TRUE, cluster_cols=FALSE,
         color=colorRampPalette(c("#3366CC","white","#CC3333"))(100),
         breaks=seq(-0.6,0.6,length.out=101),
         display_numbers=sig_sym, fontsize_number=14,
         fontsize_row=9, fontsize_col=10,
         main="CR-Keratinization (8 Cohorts)", angle_col=45, cellwidth=30, cellheight=14)
dev.off(); cat("Heatmap: Fig3A_8cohort_heatmap.pdf\n")

# Fisher volcano
master$neg_log_p <- -log10(master$fisher_p + 1e-300)
master$sig_label <- ifelse(master$fisher_p<1e-10,"p<1e-10",ifelse(master$fisher_p<1e-5,"p<1e-5","ns"))
png("figures/Fig3C_fisher_meta_8cohort.png", width=800, height=600, res=120)
ggplot(master, aes(x=reorder(gene,-neg_log_p), y=neg_log_p, fill=sig_label)) +
  geom_bar(stat="identity") + scale_fill_manual(values=c("p<1e-10"="darkred","p<1e-5"="orange","ns"="grey80")) +
  labs(x="", y="-log10(Fisher meta-p)", title="8-Cohort Fisher Meta-Analysis") +
  theme_minimal() + theme(axis.text.x=element_text(angle=45, hjust=1, size=8), legend.position="top")
dev.off(); cat("Volcano: Fig3C_fisher_meta_8cohort.png\n")

# Save
write.csv(master, "data/cross_cohort_consistency_8cohort.csv", row.names=FALSE)
saveRDS(master, "data/master_8cohort.rds")
cat("Saved: cross_cohort_consistency_8cohort.csv, master_8cohort.rds\nDone.\n")
