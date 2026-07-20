cat("=== GSE53622: CR Gene - Keratinization Correlation ===\n\n")

suppressPackageStartupMessages(library(org.Hs.eg.db))

# 1. Load data
load("E:/ESCC/Chen/GSE53624/GSE53622_GSE53624.RData")
cat(sprintf("[1] GSE53622_expr: %d ENSG x %d samples\n", nrow(GSE53622_expr), ncol(GSE53622_expr)))

# 2. ENSG -> Symbol mapping
ensg_ids <- rownames(GSE53622_expr)
symbol_map <- suppressMessages(
  AnnotationDbi::select(org.Hs.eg.db, keys=ensg_ids,
                         columns="SYMBOL", keytype="ENSEMBL")
)
keep <- !is.na(symbol_map$SYMBOL) & !duplicated(symbol_map$ENSEMBL)
symbol_map <- symbol_map[keep, ]

# Build expression matrix with gene symbols
emat <- GSE53622_expr[symbol_map$ENSEMBL, , drop=FALSE]
rownames(emat) <- symbol_map$SYMBOL
cat(sprintf("[2] Mapped: %d genes with symbols\n", nrow(emat)))

# Check if values need log2 (raw vs already normalized)
v <- as.numeric(emat[1, ])
cat(sprintf("[3] Value range: [%.1f, %.1f]\n", min(v), max(v)))
if(max(v) > 100) {
  cat("    Applying log2 transformation (values > 100)\n")
  emat <- log2(emat + 1)
} else {
  cat("    Values appear already log-normalized, skipping log2\n")
}

# 3. Define gene sets
cr_genes <- c("HDAC1","HDAC2","HDAC3","HDAC5","HDAC6","HDAC7","HDAC8",
              "HDAC9","HDAC10","HDAC11",
              "CREBBP","EP300","GTF3C1","KAT2A","KAT2B","KAT5","KAT6A",
              "KAT6B","KAT7","KAT8","CLOCK",
              "INO80","RUVBL1","RUVBL2","ACTR5","ACTR8")
krt_genes <- c("KRT1","KRT5","KRT10","KRT14","KRT16","KRT17","KRT6A",
               "IVL","LOR","SPRR1B","TGM1","S100A2")

cr_avail <- intersect(cr_genes, rownames(emat))
krt_avail <- intersect(krt_genes, rownames(emat))
cat(sprintf("[4] CR genes: %d/%d  KRT genes: %d/%d\n",
    length(cr_avail), length(cr_genes), length(krt_avail), length(krt_genes)))
if(length(cr_avail) < length(cr_genes)) {
  cat("    Missing CR:", paste(setdiff(cr_genes, rownames(emat)), collapse=", "), "\n")
}
if(length(krt_avail) < length(krt_genes)) {
  cat("    Missing KRT:", paste(setdiff(krt_genes, rownames(emat)), collapse=", "), "\n")
}

# 4. Z-score per gene
emat_z <- t(scale(t(emat)))

# 5. Keratinization score
krt_score <- colMeans(emat_z[krt_avail, , drop=FALSE])
cat(sprintf("[5] Keratinization score: mean=%.2f sd=%.2f\n", mean(krt_score), sd(krt_score)))

# 6. Correlate each CR gene with KRT score
cat("\n[6] CR gene - keratinization correlation\n\n")
cat(sprintf("%-10s %8s %8s %s\n", "Gene", "r", "p-value", ""))
cat("----------  --------  --------  ------\n")

results <- data.frame(Gene=cr_avail, r=NA, p=NA, stringsAsFactors=FALSE)
for(i in seq_along(cr_avail)) {
  g <- cr_avail[i]
  ct <- cor.test(emat_z[g, ], krt_score, method="pearson")
  results$r[i] <- round(ct$estimate, 3)
  results$p[i] <- ct$p.value
  sig <- if(ct$p.value < 0.05) "**" else if(ct$p.value < 0.10) "*" else ""
  cat(sprintf("%-10s %8.3f %8.4f %s\n", g, ct$estimate, ct$p.value, sig))
}

# 7. Summary statistics
n_sig <- sum(results$p < 0.05)
n_pos <- sum(results$r > 0 & results$p < 0.05)
n_neg <- sum(results$r < 0 & results$p < 0.05)
n_total <- nrow(results)

cat(sprintf("\n[7] Summary: %d/%d (%.1f%%) significant at p<0.05\n",
    n_sig, n_total, 100*n_sig/n_total))
cat(sprintf("    Positive: %d, Negative: %d\n", n_pos, n_neg))

# Binomial test
bt <- binom.test(n_sig, n_total, p=0.05, alternative="greater")
cat(sprintf("    Binomial test: p = %.2e\n\n", bt$p.value))

cat("Done.\n")
