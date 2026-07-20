# ============================================================
# Nature-Figure Regeneration: Batch 2 ? Bulk figures
# ============================================================
suppressPackageStartupMessages({library(ggplot2); library(svglite)})
setwd("C:/Users/Administrator/Documents/CR-score")
NBL <- "#0F4D92"; NRD <- "#B64342"; NGY <- "#767676"; NDK <- "#333333"

# ---- bulk_TCGA_Module2_vs_Keratinization ----
tcga_full <- read.table("E:/ESCC/TCGA/TCGA-ESCA.htseq_FPKM.ESCC.txt",
                         header=TRUE, row.names=NULL, check.names=FALSE, sep="\t", stringsAsFactors=FALSE)
tcga_expr <- as.matrix(tcga_full[,-(1:2)]); rownames(tcga_expr) <- tcga_full[,2]
tcga_expr <- tcga_expr[!duplicated(rownames(tcga_expr)) & rownames(tcga_expr)!="",]
mode(tcga_expr) <- "numeric"; tcga_expr <- log2(tcga_expr+1)

mod2_genes <- c("HDAC2","HDAC5","HDAC6","HDAC9","KAT2B","KAT5","KAT7","KAT8","RUVBL1","RUVBL2","ACTR5")
krt_genes <- c("KRT1","KRT5","KRT10","KRT14","KRT16","KRT17","KRT6A","KRT75","IVL","LOR","SPRR1A","SPRR1B","SPRR2D","SPRR2E","TGM1","TGM3","S100A2","FLG","FLG2","DSP","DSG1","DSG3")

krt_ok <- intersect(krt_genes, rownames(tcga_expr))
mod2_ok <- intersect(mod2_genes, rownames(tcga_expr))
krt_score <- colMeans(t(scale(t(tcga_expr[krt_ok,]))), na.rm=TRUE)
mod2_score <- colMeans(t(scale(t(tcga_expr[mod2_ok,]))), na.rm=TRUE)
r_tc <- cor.test(mod2_score, krt_score)

df_tc <- data.frame(Module2=mod2_score, Keratinization=krt_score)
svglite("pipeline_clean_s1s6/figures_v3/bulk_TCGA_Module2_vs_Keratinization.svg", width=8, height=7)
print(ggplot(df_tc, aes(x=Module2, y=Keratinization)) +
  geom_point(alpha=0.6, size=2, color=NBL) +
  geom_smooth(method="lm", color=NRD, se=TRUE) +
  annotate("text", x=Inf, y=-Inf, hjust=1.1, vjust=-1, size=4, fontface="bold", color=NDK,
           label=sprintf("R=%.3f  P=%.2e", r_tc$estimate, r_tc$p.value)) +
  labs(title="TCGA-ESCC: Module 2 vs Keratinization Score",
       subtitle=sprintf("%d samples | %d KRT genes, %d CR genes", length(mod2_score), length(krt_ok), length(mod2_ok)),
       x="Module 2 Score (11 CR genes)", y="Keratinization Score") +
  theme_minimal(base_size=9) +
  theme(plot.title=element_text(color=NDK, face="bold", size=10),
        plot.subtitle=element_text(color=NGY, size=8),
        panel.grid.minor=element_blank()))
dev.off()
cat("TCGA scatter DONE\n")

# ---- bulk_CRcluster_Module2_boxplot ----
sch <- readRDS("data/results/step1_clean_sch.rds")
clusters <- readRDS("data/results/step4_clean_clusters.rds")
sch_expr <- sch$expr_full
mod2_ok_sch <- intersect(mod2_genes, rownames(sch_expr))
mod2_sch <- colMeans(t(scale(t(sch_expr[mod2_ok_sch,]))), na.rm=TRUE)
mod2_active <- mod2_sch[clusters$cr_active]
mod2_silent <- mod2_sch[clusters$cr_silent]
pval_sch <- wilcox.test(mod2_active, mod2_silent)$p.value

df_sch <- rbind(data.frame(Cluster="CR-active", Module2=mod2_active),
                data.frame(Cluster="CR-silent", Module2=mod2_silent))
svglite("pipeline_clean_s1s6/figures_v3/bulk_CRcluster_Module2_boxplot.svg", width=6, height=5.5)
print(ggplot(df_sch, aes(x=Cluster, y=Module2, fill=Cluster)) +
  geom_violin(alpha=0.55, draw_quantiles=0.5, color=NA) +
  geom_boxplot(width=0.12, alpha=0.5, outlier.shape=NA, color=NDK, linewidth=0.3) +
  scale_fill_manual(values=c("CR-active"=NRD,"CR-silent"=NBL)) +
  annotate("text", x=1.5, y=max(df_sch$Module2)*1.05, label=sprintf("P=%.2e", pval_sch), size=3.5, color=NDK) +
  labs(title="Module 2 Score by CR Cluster (SCH)",
       subtitle=sprintf("CR-active n=%d | CR-silent n=%d", length(mod2_active), length(mod2_silent)),
       y="Module 2 Score") +
  theme_minimal(base_size=9) +
  theme(plot.title=element_text(color=NDK, face="bold", size=10),
        plot.subtitle=element_text(color=NGY, size=8),
        legend.position="none", panel.grid.major.x=element_blank(), panel.grid.minor=element_blank()))
dev.off()
cat("SCH boxplot DONE\n")
cat("=== BULK BATCH DONE ===\n")
