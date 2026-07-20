cat("=== GSE130078: CR Gene - Keratinization ===\n\n")
suppressPackageStartupMessages(library(org.Hs.eg.db))

tpm <- read.table("E:/ESCC/Chen/GSE130078/GSE130078.tumor.TPM.txt",
                  header=TRUE, sep="\t", row.names=1, check.names=FALSE)
cat(sprintf("[1] %d ENSG x %d tumors\n", nrow(tpm), ncol(tpm)))

# ENSG -> Symbol, merge duplicates by taking mean
ensg_ids <- gsub("\\..*", "", rownames(tpm))
symbols <- mapIds(org.Hs.eg.db, keys=ensg_ids, column="SYMBOL",
                  keytype="ENSEMBL", multiVals="first")
# Collapse: for each unique symbol, take mean of all ENSGs mapping to it
sym_list <- split(seq_len(nrow(tpm)), symbols)
sym_list <- sym_list[names(sym_list) != "" & !is.na(names(sym_list))]
tpm_uniq <- do.call(rbind, lapply(names(sym_list), function(s) {
  colMeans(tpm[sym_list[[s]], , drop=FALSE], na.rm=TRUE)
}))
rownames(tpm_uniq) <- names(sym_list)
cat(sprintf("[2] %d unique gene symbols\n", nrow(tpm_uniq)))

# log2
if(max(tpm_uniq, na.rm=TRUE) > 100) {
  cat(sprintf("[3] log2 (max=%.1f)\n", max(tpm_uniq, na.rm=TRUE)))
  tpm_uniq <- log2(tpm_uniq + 1)
}

# Gene sets
cr_genes <- c("HDAC1","HDAC2","HDAC3","HDAC5","HDAC6","HDAC7","HDAC8","HDAC9","HDAC10","HDAC11",
              "CREBBP","EP300","GTF3C1","KAT2A","KAT2B","KAT5","KAT6A","KAT6B","KAT7","KAT8","CLOCK",
              "INO80","RUVBL1","RUVBL2","ACTR5","ACTR8")
krt_genes <- c("KRT1","KRT5","KRT10","KRT14","KRT16","KRT17","KRT6A","KRT75",
               "IVL","LOR","SPRR1B","TGM1","S100A2","FLG","DSP")
cr_f <- intersect(cr_genes, rownames(tpm_uniq))
kr_f <- intersect(krt_genes, rownames(tpm_uniq))
cat(sprintf("[4] CR:%d/%d KRT:%d/%d\n", length(cr_f), 26, length(kr_f), length(krt_genes)))

# Correlation
tpm_z <- t(scale(t(tpm_uniq)))
krt_score <- colMeans(tpm_z[kr_f, , drop=FALSE], na.rm=TRUE)
cat("[5] Correlation\n\n")
cat(sprintf("%-10s %8s %8s %s\n", "Gene","r","p-value",""))
for(g in cr_f) {
  ct <- cor.test(tpm_z[g,], krt_score, method="pearson")
  s <- if(ct$p.value<0.05) "**" else if(ct$p.value<0.10) "*" else ""
  cat(sprintf("%-10s %8.3f %8.4f %s\n", g, ct$estimate, ct$p.value, s))
}

# Summary
sig_r <- sapply(cr_f, function(g) cor.test(tpm_z[g,], krt_score)$p.value)
n_sig <- sum(sig_r < 0.05)
bt <- binom.test(n_sig, length(cr_f), p=0.05, alternative="greater")
cat(sprintf("\n[6] %d/%d (%.0f%%) p<0.05  binomial p=%.2e\n",
    n_sig, length(cr_f), 100*n_sig/length(cr_f), bt$p.value))
cat("Done.\n")
