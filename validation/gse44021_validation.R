cat("=== GSE44021: CR Gene - Keratinization ===\n\n")

# 1. Probe annotation - read all columns, keep 1 and 11
gpl <- read.table("E:/ESCC/Chen/GSE44021/GPL570-55999.txt",
                  sep="\t", header=FALSE, skip=200, comment.char="", fill=TRUE)
gpl <- gpl[, c(1, 11)]
colnames(gpl) <- c("probe", "symbol")
gpl <- gpl[gpl$symbol != "" & !is.na(gpl$symbol), ]
gpl <- gpl[!duplicated(gpl$probe), ]
cat(sprintf("[1] %d probes -> %d unique genes\n", nrow(gpl), length(unique(gpl$symbol))))

# 2. Expression
cat("[2] Loading expression\n")
expr_all <- read.table(gzfile("E:/ESCC/Chen/GSE44021/GSE44021_common_probes_data.txt.gz"),
                       header=TRUE, sep="\t", row.names=1)
tumor_cols <- grep("T$", colnames(expr_all), value=TRUE)
expr_t <- as.matrix(expr_all[, tumor_cols])
mode(expr_t) <- "numeric"
cat(sprintf("  %d probes x %d tumors\n", nrow(expr_t), ncol(expr_t)))

# 3. Probe -> Gene
probes <- intersect(rownames(expr_t), gpl$probe)
expr_t <- expr_t[probes, ]
map <- setNames(gpl$symbol[match(probes, gpl$probe)], probes)
gene_expr <- apply(expr_t, 2, function(x) tapply(x, map[rownames(expr_t)], mean, na.rm=TRUE))
cat(sprintf("[3] %d genes\n", nrow(gene_expr)))

# 4. Scale
if(max(gene_expr, na.rm=TRUE) > 100) {
  cat(sprintf("[4] log2 (max=%.1f)\n", max(gene_expr, na.rm=TRUE)))
  gene_expr <- log2(gene_expr + 1)
} else { cat(sprintf("[4] max=%.1f, skip log2\n", max(gene_expr, na.rm=TRUE))) }

# 5. Gene sets
cr_genes <- c("HDAC1","HDAC2","HDAC3","HDAC5","HDAC6","HDAC7","HDAC8","HDAC9","HDAC10","HDAC11",
              "CREBBP","EP300","GTF3C1","KAT2A","KAT2B","KAT5","KAT6A","KAT6B","KAT7","KAT8","CLOCK",
              "INO80","RUVBL1","RUVBL2","ACTR5","ACTR8")
krt_genes <- c("KRT1","KRT5","KRT10","KRT14","KRT16","KRT17","KRT6A","KRT75",
               "IVL","LOR","SPRR1B","TGM1","S100A2","FLG","DSP")
cr_f <- intersect(cr_genes, rownames(gene_expr))
kr_f <- intersect(krt_genes, rownames(gene_expr))
cat(sprintf("[5] CR:%d/%d KRT:%d/%d\n", length(cr_f), 26, length(kr_f), length(krt_genes)))

# 6. Correlation
gene_expr_z <- t(scale(t(gene_expr)))
krt_score <- colMeans(gene_expr_z[kr_f, , drop=FALSE], na.rm=TRUE)
cat("[6] Correlation\n\n")
cat(sprintf("%-10s %8s %8s %s\n", "Gene","r","p-value",""))
for(g in cr_f) {
  ct <- cor.test(gene_expr_z[g,], krt_score, method="pearson")
  s <- if(ct$p.value<0.05) "**" else if(ct$p.value<0.10) "*" else ""
  cat(sprintf("%-10s %8.3f %8.4f %s\n", g, ct$estimate, ct$p.value, s))
}

# 7. Summary
sig_r <- sapply(cr_f, function(g) cor.test(gene_expr_z[g,], krt_score)$p.value)
n_sig <- sum(sig_r < 0.05)
bt <- binom.test(n_sig, length(cr_f), p=0.05, alternative="greater")
cat(sprintf("\n[7] %d/%d (%.0f%%) p<0.05  binomial p=%.2e\n",
    n_sig, length(cr_f), 100*n_sig/length(cr_f), bt$p.value))
cat("Done.\n")
