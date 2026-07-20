cat("==============================================================\n")
cat("=== Step 2: ssGSEA CR Category Enrichment Scoring ===\n")
cat("=== Paper reproduction: 16 CR categories, GSVA::gsva ===\n")
cat("==============================================================\n\n")

library(GSVA)

# ---- 1. Load step1 data ----
s1 <- readRDS("data/results/step1_clean_sch.rds")
expr <- s1$expr_full      # 35069 genes (symbols) x 155 samples, log2(TPM+1)
cat(sprintf("[1/4] Loaded: %d genes x %d samples\n", nrow(expr), ncol(expr)))

# ---- 2. Define 16 CR categories (paper Table 1) ----
cat("\n[2/4] Defining 16 CR functional categories\n")

gene_sets <- list()

# TET: DNA demethylation
gene_sets$TET <- c("TET1", "TET2", "TET3")

# HDAC: Histone deacetylase (10 in CR list, HDAC4 missing)
gene_sets$HDAC <- intersect(
  paste0("HDAC", 1:11),
  rownames(expr)
)

# HDM: Histone demethylase
gene_sets$HDM <- c("KDM1A","KDM1B","KDM2A","KDM2B","KDM3A","KDM3B",
  "KDM4A","KDM4B","KDM4C","KDM4D","KDM4E","KDM5A","KDM5B","KDM5C",
  "KDM5D","KDM6A","KDM6B","KDM7A","KDM8","JMJD1C","PHF2","PHF8",
  "RIOX1","RIOX2","UTY")

# DNMT: DNA methyltransferase
gene_sets$DNMT <- c("DNMT1", "DNMT3A", "DNMT3B")

# HAT: Histone acetyltransferase
gene_sets$HAT <- c("CREBBP","EP300","GTF3C1","KAT2A","KAT2B","KAT5",
  "KAT6A","KAT6B","KAT7","KAT8","CLOCK")

# HMT: Histone methyltransferase
gene_sets$HMT <- c("ASH1L","ASH2L","DOT1L","EZH2","NSD2","PRMT5",
  "SMYD3","SUV39H1","SUV39H2","MEN1","NSD3","SETD1A","SETD1B",
  "SETD2","SETD7","SETDB2","SMYD2","SUZ12","KMT2C","KMT2E",
  "PRDM2","KMT5A","RBBP5","KMT5B","WDR5","KMT2B")

# DM_reader: DNA methylation reader
gene_sets$DM_reader <- c("MECP2","MBD1","MBD2","MBD4","ZBTB33","UHRF1")

# SWI/SNF: Chromatin remodeling
gene_sets$SWI_SNF <- c("SMARCC1","SMARCC2","SMARCD1","SMARCD2","SMARCD3",
  "ACTL6A","ACTL6B","SMARCB1","SMARCA2","SMARCA4","ARID1A","ARID1B",
  "SMARCE1","ARID2","PBRM1","DPF1","DPF2","DPF3","EP400","PHF10",
  "GATAD2A","GATAD2B","TFPT","YY1","BAZ1A","BAZ1B","CHRAC1","POLE3")

# INO80: INO80 remodeling complex
gene_sets$INO80 <- c("INO80","RUVBL1","RUVBL2","ACTR5","ACTR8")

# ISWI: ISWI remodeling factor
gene_sets$ISWI <- c("SMARCA1","SMARCA5","RSF1")

# NuRD: Nucleosome remodeling
gene_sets$NuRD <- c("RBBP7","RBBP4","MTA1","MTA2","MTA3","MBD3","MBD2",
  "CHD3","CHD4")

# SIRT: Sirtuin deacetylase
gene_sets$SIRT <- paste0("SIRT", 1:7)

# Global_CR: Nuclear lamina
gene_sets$Global_CR <- c("LMNA","LMNB1","LMNB2")

# BET: Bromodomain proteins
gene_sets$BET <- c("BRD2","BRD3","BRD4","BRD7","BRD8","BRDT","BRWD1",
  "CECR2","NCOA3","TAF1L")

# Other_CR: genes not in any specific category
all_cr <- s1$cr_genes  # 210 available CR genes
assigned <- unique(unlist(gene_sets))
gene_sets$Other_CR <- setdiff(all_cr, assigned)

# HM_reader: Histone methylation reader (remaining after all others)
# Per paper: 67 genes, mostly from the HM_reader group in CR_gene_list
assigned2 <- unique(unlist(gene_sets))
gene_sets$HM_reader <- setdiff(all_cr, assigned2)

# Filter to available genes and report
cat("\n  Category          Defined  Available (in expr)\n")
cat("  ----------------  -------  -------------------\n")
gene_sets_final <- list()
for(nm in names(gene_sets)) {
  av <- intersect(gene_sets[[nm]], rownames(expr))
  if(length(av) >= 2) {
    gene_sets_final[[nm]] <- av
    cat(sprintf("  %-18s %4d     %4d\n", nm, length(gene_sets[[nm]]), length(av)))
  } else {
    cat(sprintf("  %-18s %4d     %4d  (SKIPPED: <2 genes)\n",
                nm, length(gene_sets[[nm]]), length(av)))
  }
}
cat(sprintf("\n  Final gene sets: %d categories\n", length(gene_sets_final)))

# ---- 3. Run ssGSEA ----
n_samples <- ncol(expr)
cat(sprintf("\n[3/4] Running ssGSEA on %d samples x %d categories...\n",
            n_samples, length(gene_sets_final)))

set.seed(123)
t0 <- Sys.time()
ssgsea_scores <- gsva(expr, gene_sets_final, method="ssgsea",
                      kcdf="Gaussian", min.sz=2, max.sz=Inf,
                      ssgsea.norm=TRUE, verbose=FALSE)
t1 <- Sys.time()
cat(sprintf("  Done in %.1f seconds\n", as.numeric(difftime(t1, t0, units="secs"))))

# Report score distribution
cat("\n  Category          Mean     SD       Min      Max\n")
cat("  ----------------  -------  -------  -------  -------\n")
for(i in 1:nrow(ssgsea_scores)) {
  cat(sprintf("  %-18s %7.3f  %7.3f  %7.3f  %7.3f\n",
    rownames(ssgsea_scores)[i],
    mean(ssgsea_scores[i,]), sd(ssgsea_scores[i,]),
    min(ssgsea_scores[i,]), max(ssgsea_scores[i,])))
}

# ---- 4. Save ----
cat("\n[4/4] Saving results\n")
out_path <- "data/results/step2_clean_ssgsea.rds"
saveRDS(ssgsea_scores, out_path)

cat("==============================================================\n")
cat(sprintf("Step 2 COMPLETE. Saved: %s\n", out_path))
cat(sprintf("  Categories: %d\n", nrow(ssgsea_scores)))
cat(sprintf("  Samples:    %d\n", ncol(ssgsea_scores)))
cat("==============================================================\n")
