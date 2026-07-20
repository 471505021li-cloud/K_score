cat("=== Save 4-cohort correlation results ===\n\n")

save_cor <- function(path, expr_data, cr_genes, krt_genes, cohort_name) {
  cr_f <- intersect(cr_genes, rownames(expr_data))
  kr_f <- intersect(krt_genes, rownames(expr_data))
  cat(sprintf("%s: CR=%d/%d KRT=%d/%d\n", cohort_name,
      length(cr_f), 26, length(kr_f), length(krt_genes)))
  z <- t(scale(t(expr_data)))
  ks <- colMeans(z[kr_f, , drop=FALSE], na.rm=TRUE)
  res <- do.call(rbind, lapply(cr_f, function(g) {
    ct <- cor.test(z[g,], ks, method="pearson")
    data.frame(gene=g, r=as.numeric(ct$estimate), p=ct$p.value, stringsAsFactors=FALSE)
  }))
  saveRDS(res, path)
  res
}

cr_genes <- c("HDAC1","HDAC2","HDAC3","HDAC5","HDAC6","HDAC7","HDAC8","HDAC9","HDAC10","HDAC11",
              "CREBBP","EP300","GTF3C1","KAT2A","KAT2B","KAT5","KAT6A","KAT6B","KAT7","KAT8","CLOCK",
              "INO80","RUVBL1","RUVBL2","ACTR5","ACTR8")
krt_genes <- c("KRT1","KRT5","KRT10","KRT14","KRT16","KRT17","KRT6A","KRT75",
               "IVL","LOR","SPRR1B","TGM1","S100A2","FLG","DSP")

# SCH
cat("[SCH] "); s1 <- readRDS("data/results/step1_clean_sch.rds")
cor_sch <- save_cor("data/results/cor_sch.rds", as.matrix(s1$expr_full), cr_genes, krt_genes, "SCH")

# GSE53622
cat("[GSE53622] "); load("E:/ESCC/Chen/GSE53624/GSE53622_GSE53624.RData")
suppressPackageStartupMessages(library(org.Hs.eg.db))
ensg <- rownames(GSE53622_expr)
sm <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys=ensg, columns="SYMBOL", keytype="ENSEMBL"))
sm <- sm[!is.na(sm$SYMBOL) & !duplicated(sm$ENSEMBL), ]
emat22 <- GSE53622_expr[sm$ENSEMBL,]; rownames(emat22) <- sm$SYMBOL
if(max(emat22) > 100) emat22 <- log2(emat22 + 1)
cor_gse53622 <- save_cor("data/results/cor_gse53622.rds", emat22, cr_genes, krt_genes, "GSE53622")

# GSE44021
cat("[GSE44021] "); gpl <- read.table("E:/ESCC/Chen/GSE44021/GPL570-55999.txt", sep="\t", header=FALSE, skip=200, comment.char="", fill=TRUE, stringsAsFactors=FALSE)
gpl <- gpl[, c(1,11)]; colnames(gpl) <- c("probe","symbol")
gpl <- gpl[gpl$symbol!="" & !is.na(gpl$symbol) & !duplicated(gpl$probe), ]
ea <- read.table(gzfile("E:/ESCC/Chen/GSE44021/GSE44021_common_probes_data.txt.gz"), header=TRUE, sep="\t", row.names=1)
et <- as.matrix(ea[, grep("T$", colnames(ea))]); mode(et) <- "numeric"
pp <- intersect(rownames(et), gpl$probe); et <- et[pp,]
mp <- setNames(gpl$symbol[match(pp, gpl$probe)], pp)
ge21 <- apply(et, 2, function(x) tapply(x, mp[rownames(et)], mean, na.rm=TRUE))
if(max(ge21)>100) ge21 <- log2(ge21+1)
cor_gse44021 <- save_cor("data/results/cor_gse44021.rds", ge21, cr_genes, krt_genes, "GSE44021")

# GSE130078
cat("[GSE130078] "); suppressPackageStartupMessages(library(org.Hs.eg.db))
tp <- read.table("E:/ESCC/Chen/GSE130078/GSE130078.tumor.TPM.txt", header=TRUE, sep="\t", row.names=1, check.names=FALSE)
ensg <- gsub("\\..*", "", rownames(tp))
sym <- mapIds(org.Hs.eg.db, keys=ensg, column="SYMBOL", keytype="ENSEMBL", multiVals="first")
sl <- split(seq_len(nrow(tp)), sym); sl <- sl[names(sl)!="" & !is.na(names(sl))]
tu <- do.call(rbind, lapply(names(sl), function(s) colMeans(tp[sl[[s]],,drop=FALSE], na.rm=TRUE)))
rownames(tu) <- names(sl); if(max(tu)>100) tu <- log2(tu+1)
cor_gse130078 <- save_cor("data/results/cor_gse130078.rds", tu, cr_genes, krt_genes, "GSE130078")

cat("\nAll 4 cohorts saved.\n")
