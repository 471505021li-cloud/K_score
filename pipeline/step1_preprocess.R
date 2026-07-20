cat("==============================================================\n")
cat("=== Step 1: Unified Data Preprocessing (SCH Cohort) ===\n")
cat("=== Paper reproduction: clean single-source pipeline ===\n")
cat("==============================================================\n\n")

suppressPackageStartupMessages(library(org.Hs.eg.db))

# ---- 1. Read raw TPM (ENSG IDs, 155 tumor samples) ----
tpm_path <- "E:/ESCC/SCH/BaiduII.tumor.TPM.txt"
cat("[1/6] Loading raw TPM from:", tpm_path, "\n")
tpm_raw <- as.matrix(read.table(tpm_path, header=TRUE, row.names=1,
                                sep="\t", check.names=FALSE))
cat(sprintf("  Dimensions: %d genes x %d samples\n", nrow(tpm_raw), ncol(tpm_raw)))
cat(sprintf("  Row format: ENSG IDs (e.g. %s)\n", head(rownames(tpm_raw), 1)))
cat(sprintf("  TPM range: [%.1f, %.1f]\n", min(tpm_raw), max(tpm_raw)))
cat(sprintf("  Zero rate: %.1f%%\n", mean(tpm_raw == 0) * 100))

# ---- 2. log2(TPM+1) transformation ----
cat("\n[2/6] log2(TPM+1) transformation\n")
tpm_log <- log2(tpm_raw + 1)
cat(sprintf("  Transformed range: [%.1f, %.1f]\n", min(tpm_log), max(tpm_log)))

# ---- 3. ENSG -> Gene Symbol mapping via org.Hs.eg.db ----
cat("\n[3/6] Mapping ENSG to Gene Symbols via org.Hs.eg.db\n")
ensg_ids <- rownames(tpm_log)
symbol_map <- suppressMessages(
  AnnotationDbi::select(org.Hs.eg.db, keys=ensg_ids,
                         columns="SYMBOL", keytype="ENSEMBL")
)
cat(sprintf("  ENSG IDs: %d\n", length(ensg_ids)))
cat(sprintf("  Mapped to symbols: %d\n", sum(!is.na(symbol_map$SYMBOL))))
cat(sprintf("  Unmapped ENSG: %d\n", sum(is.na(symbol_map$SYMBOL))))

# Keep only mapped genes, use first symbol for multi-mapped ENSGs
keep <- !is.na(symbol_map$SYMBOL) & !duplicated(symbol_map$ENSEMBL)
symbol_map <- symbol_map[keep, ]
tpm_log <- tpm_log[symbol_map$ENSEMBL, , drop=FALSE]
rownames(tpm_log) <- symbol_map$SYMBOL
cat(sprintf("  Final: %d genes with symbols\n", nrow(tpm_log)))

# ---- 4. Match with clinical data (positional alignment) ----
cat("\n[4/6] Matching expression samples with clinical data\n")
id_map <- read.csv("data/processed/sample_id_map.csv",
                   stringsAsFactors=FALSE, fileEncoding="UTF-8-BOM")
id_sch <- id_map[id_map$cohort == "SCH", ]
stopifnot(nrow(id_sch) == 155)
cat(sprintf("  Sample map: %d SCH rows in positional alignment\n", nrow(id_sch)))

clin <- read.table("data/prepared/SCH_clinical_clean.tsv",
                   header=TRUE, sep="\t", row.names=1,
                   fill=TRUE, check.names=FALSE)
cat(sprintf("  Clinical: %d rows\n", nrow(clin)))
stopifnot(nrow(clin) == 155)

cat("  Positional alignment verified (155 == 155 == 155)\n")

# Rename expression columns to clinical patient IDs (X001T format)
colnames(tpm_log) <- id_sch$patient_id

# Clinical outcomes
status <- as.numeric(clin[["Status"]])
surv_time <- as.numeric(clin[["overall survival time(day)"]])

# ---- 5. Clinical outcome summary ----
cat("\n[5/6] Clinical outcomes\n")
n_usable <- sum(!is.na(status) & !is.na(surv_time) & surv_time > 0)
cat(sprintf("  Usable with survival data: %d / %d\n", n_usable, ncol(tpm_log)))
cat(sprintf("  Events (died): %d  Censored: %d\n",
            sum(status == 1, na.rm=TRUE),
            sum(status == 0, na.rm=TRUE)))
cat(sprintf("  Survival range: [%.0f, %.0f] days\n",
            min(surv_time, na.rm=TRUE), max(surv_time, na.rm=TRUE)))

# ---- 6. Extract CR genes ----
cat("\n[6/6] Extracting CR genes\n")
cr_genes_raw <- readLines("data/prepared/CR_gene_list.txt")
cr_genes <- cr_genes_raw[cr_genes_raw != ""]
cr_genes <- cr_genes[!grepl("^[0-9]+$", cr_genes)]
cat(sprintf("  CR gene list: %d genes\n", length(cr_genes)))

cr_available <- intersect(cr_genes, rownames(tpm_log))
cr_missing <- setdiff(cr_genes, rownames(tpm_log))
cat(sprintf("  Available in TPM: %d / %d\n", length(cr_available), length(cr_genes)))
if(length(cr_missing) > 0) {
  cat(sprintf("  Missing: %s\n", paste(cr_missing, collapse=", ")))
}

# CR gene expression sub-matrix
tpm_cr <- tpm_log[cr_available, , drop=FALSE]
cat(sprintf("  CR expression matrix: %d genes x %d samples\n",
            nrow(tpm_cr), ncol(tpm_cr)))

# ---- Save ----
result <- list(
  expr_full   = tpm_log,
  expr_cr     = tpm_cr,
  cr_genes    = cr_available,
  cr_missing  = cr_missing,
  status      = status,
  surv_time   = surv_time,
  clin        = clin,
  id_map      = id_sch,
  n_samples    = ncol(tpm_log),
  n_genes      = nrow(tpm_log),
  n_cr_genes   = length(cr_available)
)

out_path <- "data/results/step1_clean_sch.rds"
saveRDS(result, out_path)

cat("\n==============================================================\n")
cat(sprintf("Step 1 COMPLETE. Saved: %s\n", out_path))
cat(sprintf("  Total genes (symbol): %d\n", result$n_genes))
cat(sprintf("  CR genes available:   %d\n", result$n_cr_genes))
cat(sprintf("  Samples:              %d\n", result$n_samples))
cat("==============================================================\n")
