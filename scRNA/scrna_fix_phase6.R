# ============================================================
# Phase 6: Save final outputs
# Run AFTER Phase 4
# ============================================================
library(Seurat)
setwd("C:/Users/Administrator/Documents/CR-score")

epi <- readRDS("pipeline_clean_s1s6/scRNA/epi_harmony.rds")
cat(sprintf("Loaded epi: %d cells (from Phase 3/4)\n", ncol(epi)))

# ============================================================
# Phase 5: Pseudotime — SKIPPED (monocle3 not available for R 4.6)
# ============================================================
cat("\n=== Phase 5 SKIPPED (monocle3 unavailable for R 4.6) ===\n")
pt <- NULL

# ============================================================
# Phase 6: Save
# ============================================================
saveRDS(epi, "pipeline_clean_s1s6/scRNA/epi_final.rds")

write.csv(data.frame(
  cell = colnames(epi),
  patient = epi[["orig.ident"]][,1],
  cluster = epi[["seurat_clusters"]][,1],
  K_score = epi[["Keratinscore1"]][,1],
  CR_score = epi[["CRscore1"]][,1],
  stringsAsFactors = FALSE
), "pipeline_clean_s1s6/scRNA/epi_cell_scores_fixed.csv", row.names = FALSE)

# Final correlation check
k_scores <- epi[["Keratinscore1"]][,1]
cr_scores <- epi[["CRscore1"]][,1]
cor_result <- cor.test(k_scores, cr_scores)

cat(sprintf("\n=== PHASE 6 DONE ===\n"))
cat(sprintf("Epithelial cells: %d\n", ncol(epi)))
cat(sprintf("K vs CR R = %.4f, P = %.2e\n", cor_result$estimate, cor_result$p.value))
cat(sprintf("\nOutput files:\n"))
cat(sprintf("  epi_harmony.rds (CCA-corrected)\n"))
cat(sprintf("  epi_final.rds\n"))
cat(sprintf("  epi_cell_scores_fixed.csv\n"))
cat(sprintf("  6+ figures in figures_v3/\n\n"))
sessionInfo()
