cat("=== Tumor Purity Partial Correlation + Variance Decomposition ===\n\n")
library(ggplot2)

s1 <- readRDS("data/results/step1_clean_sch.rds")
expr <- as.matrix(s1$expr_full)
clin <- read.table("data/prepared/SCH_clinical_clean.tsv", header=TRUE, sep="\t", row.names=1, fill=TRUE, check.names=FALSE)
purity <- as.numeric(clin[["TumorPurity"]])
cat(sprintf("Purity range: [%.3f, %.3f] mean=%.3f\n", min(purity,na.rm=T), max(purity,na.rm=T), mean(purity,na.rm=T)))

# CR genes + keratinization genes
cr_genes <- c("HDAC1","HDAC2","HDAC3","HDAC5","HDAC6","HDAC7","HDAC8","HDAC9","HDAC10","HDAC11",
              "CREBBP","EP300","GTF3C1","KAT2A","KAT2B","KAT5","KAT6A","KAT6B","KAT7","KAT8","CLOCK",
              "INO80","RUVBL1","RUVBL2","ACTR5","ACTR8")
krt_genes <- c("KRT1","KRT5","KRT10","KRT14","KRT16","KRT17","KRT6A","KRT75",
               "IVL","LOR","SPRR1B","TGM1","S100A2","FLG","DSP")
cr_f <- intersect(cr_genes, rownames(expr))
kr_f <- intersect(krt_genes, rownames(expr))

# Filter to complete cases (purity + expression)
surv_ok <- !is.na(purity)
expr_sub <- expr[, surv_ok]
purity_sub <- purity[surv_ok]
expr_z <- t(scale(t(expr_sub)))
krt_score <- colMeans(expr_z[kr_f, , drop=FALSE], na.rm=TRUE)
cat(sprintf("Samples with purity: %d  CR:%d  KRT:%d\n", sum(surv_ok), length(cr_f), length(kr_f)))

# ---- Analysis 1: Partial correlation ----
cat("\n[Analysis 1] Purity partial correlation\n")
partial_cor <- function(x, y, z) {
  # x=CR gene, y=krt_score, z=purity; test H0: r_xy.z = 0
  n <- length(x)
  r_xy <- cor(x, y); r_xz <- cor(x, z); r_yz <- cor(y, z)
  r_xy_z <- (r_xy - r_xz * r_yz) / sqrt((1 - r_xz^2) * (1 - r_yz^2))
  t_stat <- r_xy_z * sqrt((n - 3) / (1 - r_xy_z^2))
  p_val <- 2 * pt(abs(t_stat), df=n-3, lower.tail=FALSE)
  c(r=r_xy_z, p=p_val)
}

res_unadj <- sapply(cr_f, function(g) cor.test(expr_z[g,], krt_score)$p.value)
res_adj <- sapply(cr_f, function(g) partial_cor(expr_z[g,], krt_score, purity_sub)["p"])

n_unadj <- sum(res_unadj < 0.05)
n_adj <- sum(res_adj < 0.05)
bt_unadj <- binom.test(n_unadj, length(cr_f), 0.05, alternative="greater")
bt_adj <- binom.test(n_adj, length(cr_f), 0.05, alternative="greater")

cat(sprintf("Unadjusted: %d/%d (%.0f%%) binom p=%.2e\n", n_unadj, length(cr_f), 100*n_unadj/length(cr_f), bt_unadj$p.value))
cat(sprintf("Purity-adjusted: %d/%d (%.0f%%) binom p=%.2e\n", n_adj, length(cr_f), 100*n_adj/length(cr_f), bt_adj$p.value))
cat(sprintf("Overlap: both sig=%d\n", sum(res_unadj<0.05 & res_adj<0.05)))

# Bar plot S6
df_pcor <- data.frame(
  Analysis = c("Unadjusted","Purity-adjusted"),
  Significant = c(n_unadj, n_adj),
  Total = length(cr_f),
  stringsAsFactors=FALSE
)
df_pcor$Pct <- 100 * df_pcor$Significant / df_pcor$Total
df_pcor$Analysis <- factor(df_pcor$Analysis, levels=c("Unadjusted","Purity-adjusted"))

png("C:/Users/Administrator/Documents/CR-score/pipeline_clean_s1s6/figures/FigS6_purity_pcor.png", width=600, height=500, res=120)
ggplot(df_pcor, aes(x=Analysis, y=Significant, fill=Analysis)) +
  geom_bar(stat="identity", width=0.5) +
  geom_text(aes(label=sprintf("%d/%d (%.0f%%)", Significant, Total, Pct)), vjust=-0.5, size=5) +
  scale_fill_manual(values=c("steelblue","darkorange")) +
  labs(title="CR-Keratinization: Purity Partial Correlation",
       y=sprintf("Significant genes (out of %d)", length(cr_f))) +
  ylim(0, max(df_pcor$Significant)*1.3) +
  theme_minimal() + theme(legend.position="none")
dev.off()
cat("FigS6 done.\n")

# ---- Analysis 2: Variance decomposition ----
cat("\n[Analysis 2] Variance decomposition (top 6 Fisher genes)\n")
top6 <- c("HDAC1","KAT6B","HDAC6","GTF3C1","RUVBL1","ACTR8")

var_decomp <- function(gene) {
  x <- expr_z[gene, ]
  m1 <- lm(x ~ krt_score)
  m2 <- lm(x ~ purity_sub)
  m3 <- lm(x ~ krt_score + purity_sub)
  r2_1 <- summary(m1)$r.squared
  r2_2 <- summary(m2)$r.squared
  r2_3 <- summary(m3)$r.squared
  krt_unique <- r2_3 - r2_2
  purity_unique <- r2_3 - r2_1
  shared <- r2_1 + r2_2 - r2_3
  residual <- 1 - r2_3
  c(Keratinization=krt_unique, Purity=purity_unique, Shared=shared, Residual=residual)
}

vd <- do.call(cbind, lapply(top6, var_decomp))
colnames(vd) <- top6

cat(sprintf("%-15s %8s %8s %8s %8s\n", "Gene","Krt(unique)","Purity","Shared","Residual"))
for(g in top6) cat(sprintf("%-15s %8.3f %8.3f %8.3f %8.3f\n", g, vd[1,g], vd[2,g], vd[3,g], vd[4,g]))

# Stacked barplot S7
df_vd <- data.frame(
  Gene = rep(top6, 4),
  Component = rep(rownames(vd), each=6),
  Variance = as.numeric(vd),
  stringsAsFactors=FALSE
)
df_vd$Component <- factor(df_vd$Component, levels=c("Keratinization","Purity","Shared","Residual"))

png("C:/Users/Administrator/Documents/CR-score/pipeline_clean_s1s6/figures/FigS7_variance_partition.png", width=900, height=500, res=120)
ggplot(df_vd, aes(x=Gene, y=Variance, fill=Component)) +
  geom_bar(stat="identity", position="stack") +
  scale_fill_manual(values=c("Keratinization"="#CC3333","Purity"="steelblue",
                              "Shared"="#999999","Residual"="grey90")) +
  labs(title="Variance Decomposition: CR Gene Expression",
       y="Proportion of variance explained", x="") +
  theme_minimal() + theme(axis.text.x=element_text(angle=30, hjust=1))
dev.off()
cat("FigS7 done.\n")

cat("\n=== Analysis complete ===\n")
