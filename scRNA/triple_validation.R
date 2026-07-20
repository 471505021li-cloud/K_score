# ============================================================
# Triple Validation: Module 2 across 3 platforms
# V1: TCGA Bulk (Module2 vs Keratinization)
# V2: SCH CR-clusters (Module2 in CR-active vs CR-silent)
# V3: scRNA (Module2 along K_score gradient, slingshot skipped)
# R 4.6.0 | 2026-06-12
# ============================================================
library(ggplot2)
library(svglite)
setwd("C:/Users/Administrator/Documents/CR-score")
dir.create("pipeline_clean_s1s6/figures_v3", showWarnings=FALSE, recursive=TRUE)

mod2_genes <- c("HDAC2","HDAC5","HDAC6","HDAC9","KAT2B","KAT5","KAT7","KAT8",
                "RUVBL1","RUVBL2","ACTR5")
krt_genes <- c("KRT1","KRT5","KRT10","KRT14","KRT16","KRT17","KRT6A","KRT75",
               "IVL","LOR","SPRR1A","SPRR1B","SPRR2D","SPRR2E","TGM1","TGM3",
               "S100A2","FLG","FLG2","DSP","DSG1","DSG3")

# ============================================================
# VERIFICATION 1: TCGA Bulk
# ============================================================
cat("\n=== VERIFICATION 1: TCGA Bulk ===\n")

# Read TCGA FPKM (symbol already, col1=ENSG, col2=gene_symbol, cols3+=FPKM)
tcga_full <- read.table("E:/ESCC/TCGA/TCGA-ESCA.htseq_FPKM.ESCC.txt",
                         header=TRUE, row.names=NULL, check.names=FALSE,
                         sep="\t", stringsAsFactors=FALSE)
cat(sprintf("TCGA dim: %d x %d\n", nrow(tcga_full), ncol(tcga_full)))

# Use gene symbol as rowname (col 2), FPKM from col 3 onward
# Remove duplicates keeping first occurrence
tcga_expr <- as.matrix(tcga_full[, -(1:2)])
rownames(tcga_expr) <- tcga_full[, 2]
tcga_expr <- tcga_expr[!duplicated(rownames(tcga_expr)) & rownames(tcga_expr) != "", ]
mode(tcga_expr) <- "numeric"
tcga_expr <- log2(tcga_expr + 1)
cat(sprintf("TCGA after processing: %d genes x %d samples\n", nrow(tcga_expr), ncol(tcga_expr)))

# Compute scores
krt_avail_tcga <- intersect(krt_genes, rownames(tcga_expr))
mod2_avail_tcga <- intersect(mod2_genes, rownames(tcga_expr))
cat(sprintf("KRT: %d/%d | Module2: %d/%d\n",
            length(krt_avail_tcga), length(krt_genes),
            length(mod2_avail_tcga), length(mod2_genes)))

krt_score_tcga <- colMeans(t(scale(t(tcga_expr[krt_avail_tcga, ]))), na.rm=TRUE)
mod2_score_tcga <- colMeans(t(scale(t(tcga_expr[mod2_avail_tcga, ]))), na.rm=TRUE)

cor_tcga <- cor.test(mod2_score_tcga, krt_score_tcga)
cat(sprintf("Module2 vs K: R=%.4f, P=%.2e, n=%d\n",
            cor_tcga$estimate, cor_tcga$p.value, length(mod2_score_tcga)))

# Plot
df_tcga <- data.frame(Module2=mod2_score_tcga, Keratinization=krt_score_tcga)
svglite("pipeline_clean_s1s6/figures_v3/bulk_TCGA_Module2_vs_Keratinization.svg", width=8, height=7)
print(ggplot(df_tcga, aes(x=Module2, y=Keratinization)) +
  geom_point(alpha=0.6, size=2, color="#3366CC") +
  geom_smooth(method="lm", color="#CC3333", se=TRUE) +
  annotate("text", x=Inf, y=-Inf, hjust=1.1, vjust=-1, size=5, fontface="bold",
           label=sprintf("R=%.3f\nP=%.2e", cor_tcga$estimate, cor_tcga$p.value)) +
  labs(title="TCGA-ESCC: Module 2 vs Keratinization Score",
       x="Module 2 Score (11 CR genes)", y="Keratinization Score") +
  theme_minimal(base_size=14))
dev.off()

png("pipeline_clean_s1s6/figures_v3/bulk_TCGA_Module2_vs_Keratinization.png", width=8, height=7, units="in", res=300)
print(ggplot(df_tcga, aes(x=Module2, y=Keratinization)) +
  geom_point(alpha=0.6, size=2, color="#3366CC") +
  geom_smooth(method="lm", color="#CC3333", se=TRUE) +
  annotate("text", x=Inf, y=-Inf, hjust=1.1, vjust=-1, size=5, fontface="bold",
           label=sprintf("R=%.3f\nP=%.2e", cor_tcga$estimate, cor_tcga$p.value)) +
  labs(title="TCGA-ESCC: Module 2 vs Keratinization Score",
       x="Module 2 Score (11 CR genes)", y="Keratinization Score") +
  theme_minimal(base_size=14))
dev.off()
cat("V1 DONE\n")

# ============================================================
# VERIFICATION 2: SCH CR-clusters
# ============================================================
cat("\n=== VERIFICATION 2: SCH CR-clusters ===\n")

sch <- readRDS("data/results/step1_clean_sch.rds")
clusters <- readRDS("data/results/step4_clean_clusters.rds")

# Extract expression and cluster assignments
sch_expr <- sch$expr_full
sch_cr_active <- clusters$cr_active
sch_cr_silent <- clusters$cr_silent

mod2_avail_sch <- intersect(mod2_genes, rownames(sch_expr))
mod2_score_sch <- colMeans(t(scale(t(sch_expr[mod2_avail_sch, ]))), na.rm=TRUE)

mod2_active <- mod2_score_sch[sch_cr_active]
mod2_silent <- mod2_score_sch[sch_cr_silent]
pval_sch <- wilcox.test(mod2_active, mod2_silent)$p.value

cat(sprintf("CR-active (n=%d): %.4f +/- %.4f\n", length(mod2_active), mean(mod2_active), sd(mod2_active)))
cat(sprintf("CR-silent (n=%d): %.4f +/- %.4f\n", length(mod2_silent), mean(mod2_silent), sd(mod2_silent)))
cat(sprintf("Wilcoxon P = %.2e\n", pval_sch))

# Boxplot
df_sch <- rbind(
  data.frame(Cluster="CR-active", Module2=mod2_active),
  data.frame(Cluster="CR-silent", Module2=mod2_silent))

svglite("pipeline_clean_s1s6/figures_v3/bulk_CRcluster_Module2_boxplot.svg", width=6, height=6)
print(ggplot(df_sch, aes(x=Cluster, y=Module2, fill=Cluster)) +
  geom_boxplot(outlier.alpha=0.3, width=0.5) +
  scale_fill_manual(values=c("CR-active"="#CC3333","CR-silent"="#3366CC")) +
  annotate("text", x=1.5, y=max(df_sch$Module2), label=sprintf("P=%.2e", pval_sch),
           size=5, fontface="bold") +
  labs(title="Module 2 Score by CR Cluster (SCH)", y="Module 2 Score") +
  theme_minimal(base_size=14))
dev.off()

png("pipeline_clean_s1s6/figures_v3/bulk_CRcluster_Module2_boxplot.png", width=6, height=6, units="in", res=300)
print(ggplot(df_sch, aes(x=Cluster, y=Module2, fill=Cluster)) +
  geom_boxplot(outlier.alpha=0.3, width=0.5) +
  scale_fill_manual(values=c("CR-active"="#CC3333","CR-silent"="#3366CC")) +
  annotate("text", x=1.5, y=max(df_sch$Module2), label=sprintf("P=%.2e", pval_sch),
           size=5, fontface="bold") +
  labs(title="Module 2 Score by CR Cluster (SCH)", y="Module 2 Score") +
  theme_minimal(base_size=14))
dev.off()
cat("V2 DONE\n")

# ============================================================
# VERIFICATION 3: scRNA ? Module2 along K_score gradient
# (slingshot not available, use K_score as pseudotime proxy)
# ============================================================
cat("\n=== VERIFICATION 3: scRNA Module2 vs K_score ===\n")

library(Seurat)
epi <- readRDS("pipeline_clean_s1s6/scRNA/epi_final_with_modules.rds")

# Ensure Module 2 score exists in epi
mod2_avail_epi <- intersect(mod2_genes, rownames(epi))
if (!"CR_module21" %in% colnames(epi@meta.data)) {
  epi <- AddModuleScore(epi, features=list(mod2_avail_epi), name="CR_module2")
}

mod2_score_epi <- epi[["CR_module21"]][,1]
k_score_epi <- epi[["Keratinscore1"]][,1]

cor_epi <- cor.test(mod2_score_epi, k_score_epi)
cat(sprintf("Module2 vs K_score (scRNA): R=%.4f, P=%.2e, n=%d\n",
            cor_epi$estimate, cor_epi$p.value, ncol(epi)))

# Module2 along K_score binned
df_epi <- data.frame(K_score=k_score_epi, Module2=mod2_score_epi)
df_epi$K_bin <- cut(df_epi$K_score, breaks=20)
df_smooth <- aggregate(Module2 ~ K_bin, data=df_epi, FUN=mean)
df_smooth$bin_mid <- aggregate(K_score ~ K_bin, data=df_epi, FUN=mean)$K_score

svglite("pipeline_clean_s1s6/figures_v3/scRNA_Module2_vs_Kscore.svg", width=8, height=6)
print(ggplot(df_smooth, aes(x=bin_mid, y=Module2)) +
  geom_point(color="#3366CC", size=2) +
  geom_smooth(method="loess", color="#CC3333", se=TRUE, span=0.5) +
  geom_hline(yintercept=0, linetype="dashed", color="grey60") +
  annotate("text", x=Inf, y=-Inf, hjust=1.1, vjust=-1, size=5, fontface="bold",
           label=sprintf("R=%.3f\nP=%.2e", cor_epi$estimate, cor_epi$p.value)) +
  labs(title="Module 2 Score Along Keratinization Gradient (scRNA)",
       x="Keratinization Score", y="Module 2 Score") +
  theme_minimal(base_size=14))
dev.off()

png("pipeline_clean_s1s6/figures_v3/scRNA_Module2_vs_Kscore.png", width=8, height=6, units="in", res=300)
print(ggplot(df_smooth, aes(x=bin_mid, y=Module2)) +
  geom_point(color="#3366CC", size=2) +
  geom_smooth(method="loess", color="#CC3333", se=TRUE, span=0.5) +
  geom_hline(yintercept=0, linetype="dashed", color="grey60") +
  annotate("text", x=Inf, y=-Inf, hjust=1.1, vjust=-1, size=5, fontface="bold",
           label=sprintf("R=%.3f\nP=%.2e", cor_epi$estimate, cor_epi$p.value)) +
  labs(title="Module 2 Score Along Keratinization Gradient (scRNA)",
       x="Keratinization Score", y="Module 2 Score") +
  theme_minimal(base_size=14))
dev.off()
cat("V3 DONE\n")

# Save updated epi
saveRDS(epi, "pipeline_clean_s1s6/scRNA/epi_final_with_pseudotime.rds")
cat("\n=== ALL 3 VERIFICATIONS DONE ===\n")
sessionInfo()
