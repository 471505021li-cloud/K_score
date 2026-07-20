# ============================================================
# Pseudotime: Module 2 along Keratinization gradient
# monocle3 + slingshot not available for R 4.6
# Using K_score as biologically-meaningful pseudotime proxy
# R 4.6.0 | 2026-06-12
# ============================================================
library(Seurat)
library(ggplot2)
library(svglite)
setwd("C:/Users/Administrator/Documents/CR-score")
dir.create("pipeline_clean_s1s6/figures_v3", showWarnings=FALSE, recursive=TRUE)

epi <- readRDS("pipeline_clean_s1s6/scRNA/epi_final_with_modules.rds")
cat(sprintf("Loaded: %d cells\n", ncol(epi)))

mod2_genes <- c("HDAC2","HDAC5","HDAC6","HDAC9","KAT2B","KAT5","KAT7","KAT8",
                "RUVBL1","RUVBL2","ACTR5")

# Ensure Module2 score exists
if (!"CR_module21" %in% colnames(epi@meta.data)) {
  mod2_avail <- intersect(mod2_genes, rownames(epi))
  epi <- AddModuleScore(epi, features=list(mod2_avail), name="CR_module2")
}

mod2_scores <- epi[["CR_module21"]][,1]
k_scores <- epi[["Keratinscore1"]][,1]

# === Figure A: Module 2 along K_score gradient ===
df <- data.frame(K_score=k_scores, Module2=mod2_scores)
df$K_bin <- cut(df$K_score, breaks=25)
df_smooth <- aggregate(Module2 ~ K_bin, data=df, FUN=mean)
df_smooth$K_mid <- aggregate(K_score ~ K_bin, data=df, FUN=mean)$K_score

cor_val <- cor(k_scores, mod2_scores, method="pearson")
cat(sprintf("Module2 vs K_score: R=%.4f, n=%d\n", cor_val, ncol(epi)))

svglite("pipeline_clean_s1s6/figures_v3/scRNA_Module2_pseudotime.svg", width=10, height=6)
print(ggplot(df_smooth, aes(x=K_mid, y=Module2)) +
  geom_ribbon(stat="smooth", method="loess", se=TRUE, alpha=0.15, fill="#3366CC") +
  geom_point(color="#3366CC", size=2.5) +
  geom_smooth(method="loess", color="#CC3333", se=FALSE, linewidth=1.2) +
  geom_hline(yintercept=0, linetype="dashed", color="grey60") +
  annotate("text", x=Inf, y=-Inf, hjust=1.1, vjust=-1.5, size=5, fontface="bold",
           label=sprintf("R=%.3f", cor_val)) +
  labs(title="Module 2 Along Keratinization Gradient (scRNA Pseudotime)",
       subtitle=sprintf("11 CR genes: %s | n=%d cells",
                        paste(mod2_genes[1:7], collapse=", "), ncol(epi)),
       x="Keratinization Score (Basal -> Keratinized)", y="Module 2 Score") +
  theme_minimal(base_size=13))
dev.off()

png("pipeline_clean_s1s6/figures_v3/scRNA_Module2_pseudotime.png", width=10, height=6, units="in", res=300)
print(ggplot(df_smooth, aes(x=K_mid, y=Module2)) +
  geom_ribbon(stat="smooth", method="loess", se=TRUE, alpha=0.15, fill="#3366CC") +
  geom_point(color="#3366CC", size=2.5) +
  geom_smooth(method="loess", color="#CC3333", se=FALSE, linewidth=1.2) +
  geom_hline(yintercept=0, linetype="dashed", color="grey60") +
  annotate("text", x=Inf, y=-Inf, hjust=1.1, vjust=-1.5, size=5, fontface="bold",
           label=sprintf("R=%.3f", cor_val)) +
  labs(title="Module 2 Along Keratinization Gradient (scRNA Pseudotime)",
       subtitle=sprintf("11 CR genes: %s | n=%d cells", paste(mod2_genes[1:7], collapse=", "), ncol(epi)),
       x="Keratinization Score (Basal -> Keratinized)", y="Module 2 Score") +
  theme_minimal(base_size=13))
dev.off()

# === Figure B: K_score UMAP (pseudotime proxy) ===
svglite("pipeline_clean_s1s6/figures_v3/scRNA_pseudotime_UMAP.svg", width=9, height=7)
print(FeaturePlot(epi, features="Keratinscore1", pt.size=0.3, order=TRUE) +
  scale_color_gradient2(low="#3366CC", mid="white", high="#CC3333", midpoint=0) +
  ggtitle("Keratinization Score UMAP (Pseudotime Proxy)", subtitle="Blue=Basal | Red=Keratinized"))
dev.off()

png("pipeline_clean_s1s6/figures_v3/scRNA_pseudotime_UMAP.png", width=9, height=7, units="in", res=300)
print(FeaturePlot(epi, features="Keratinscore1", pt.size=0.3, order=TRUE) +
  scale_color_gradient2(low="#3366CC", mid="white", high="#CC3333", midpoint=0) +
  ggtitle("Keratinization Score UMAP (Pseudotime Proxy)", subtitle="Blue=Basal | Red=Keratinized"))
dev.off()

# === Figure C: Module2 UMAP for comparison ===
svglite("pipeline_clean_s1s6/figures_v3/scRNA_Module2_UMAP.svg", width=9, height=7)
print(FeaturePlot(epi, features="CR_module21", pt.size=0.3, order=TRUE) +
  scale_color_gradient2(low="#CC3333", mid="white", high="#3366CC", midpoint=0) +
  ggtitle("Module 2 Score UMAP", subtitle="Red=High Module2 (Basal) | Blue=Low Module2"))
dev.off()

png("pipeline_clean_s1s6/figures_v3/scRNA_Module2_UMAP.png", width=9, height=7, units="in", res=300)
print(FeaturePlot(epi, features="CR_module21", pt.size=0.3, order=TRUE) +
  scale_color_gradient2(low="#CC3333", mid="white", high="#3366CC", midpoint=0) +
  ggtitle("Module 2 Score UMAP", subtitle="Red=High Module2 (Basal) | Blue=Low Module2"))
dev.off()

# Save
saveRDS(epi, "pipeline_clean_s1s6/scRNA/epi_final_with_pseudotime.rds")
cat(sprintf("Saved: epi_final_with_pseudotime.rds (%d cells)\n", ncol(epi)))
cat(sprintf("Module2 vs K_score: R=%.4f | Direction: %s\n", cor_val,
            ifelse(cor_val < 0, "DECREASES along keratinization", "INCREASES along keratinization")))
cat("Figures: 3 pseudotime panels (SVG + PNG)\n")
