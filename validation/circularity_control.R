library(survival); library(limma); library(glmnet); library(ConsensusClusterPlus)
cat("=== Circularity Control: 100 Random 27-Gene Sets ===\n\n")
s1 <- readRDS("data/results/step1_clean_sch.rds")
expr <- as.matrix(s1$expr_full)
status <- s1$status; time <- s1$surv_time
surv_ok <- !is.na(status) & !is.na(time) & time > 0
status <- status[surv_ok]; time <- time[surv_ok]; expr <- expr[, surv_ok]
cr_genes <- c("HDAC1","HDAC2","HDAC3","HDAC5","HDAC6","HDAC7","HDAC8","HDAC9","HDAC10","HDAC11",
              "CREBBP","EP300","GTF3C1","KAT2A","KAT2B","KAT5","KAT6A","KAT6B","KAT7","KAT8","CLOCK",
              "INO80","RUVBL1","RUVBL2","ACTR5","ACTR8")
gene_pool <- setdiff(rownames(expr), cr_genes)
cat(sprintf("Pool: %d genes, %d samples, %d events\n\n", length(gene_pool), sum(surv_ok), sum(status==1)))

set.seed(123)
n_iter <- 100
results <- data.frame(iter=1:n_iter, km_p=NA, cindex=NA, n_deg=NA, n_lasso=NA, n_model=NA, stringsAsFactors=FALSE)

for(i in 1:n_iter) {
  rg <- sample(gene_pool, 27)
  re <- expr[rg, ]
  rz <- t(scale(t(re)))
  
  cc <- tryCatch(suppressMessages(suppressWarnings(
    ConsensusClusterPlus(rz, maxK=2, reps=200, pItem=0.8, clusterAlg="hc", distance="spearman", plot=NULL, seed=999+i)
  )), error=function(e) NULL)
  if(is.null(cc)) { results[i, 2:6] <- c(1, 0.5, 0, 0, 0); next }
  
  cl <- cc[[2]][["consensusClass"]]
  if(min(table(cl)) < 5) { results[i, 2:6] <- c(1, 0.5, 0, 0, 0); next }
  
  design <- model.matrix(~factor(cl))
  fit <- lmFit(expr, design); fit <- eBayes(fit)
  deg <- topTable(fit, coef=2, number=Inf, sort.by="P")
  degs <- rownames(deg)[deg$adj.P.Val < 0.05 & abs(deg$logFC) > 1]
  results$n_deg[i] <- length(degs)
  
  if(length(degs) < 3) { results[i, c("km_p","cindex","n_lasso","n_model")] <- c(1, 0.5, 0, 0); next }
  
  deg_expr <- expr[degs, ]
  cox_p <- apply(deg_expr, 1, function(g) summary(suppressWarnings(coxph(Surv(time, status) ~ g)))$coefficients[5])
  cox_genes <- names(cox_p)[cox_p < 0.10]
  if(length(cox_genes) < 2) { results[i, c("km_p","cindex","n_lasso","n_model")] <- c(1, 0.5, 0, 0); next }
  
  x <- t(deg_expr[cox_genes, , drop=FALSE])
  cvfit <- tryCatch(cv.glmnet(x, Surv(time, status), family="cox", nfolds=10), error=function(e) NULL)
  if(is.null(cvfit)) { results[i, c("km_p","cindex","n_lasso","n_model")] <- c(1, 0.5, 0, 0); next }
  
  coefs <- coef(cvfit, s="lambda.min")
  selected <- rownames(coefs)[which(coefs[,1] != 0)]
  results$n_lasso[i] <- length(selected)
  if(length(selected) < 2) { results[i, c("km_p","cindex","n_model")] <- c(1, 0.5, 0); next }
  results$n_model[i] <- length(selected)
  
  m_expr <- t(scale(t(expr[selected, , drop=FALSE])))
  score <- colSums(m_expr * as.numeric(coefs[selected, 1]))
  grp <- ifelse(score > median(score), "High", "Low")
  sdd <- survdiff(Surv(time, status) ~ grp)
  results$km_p[i] <- 1 - pchisq(sdd$chisq, df=1)
  results$cindex[i] <- concordance(Surv(time, status) ~ score)$concordance
  
  if(i %% 10 == 0) cat(sprintf(" %d/%d", i, n_iter))
}
cat(sprintf("\n\n=== Results (N=%d) ===\n", n_iter))
cat(sprintf("Models with >=2 LASSO genes: %d (%.0f%%)\n", sum(results$n_model>=2,na.rm=T), 100*sum(results$n_model>=2,na.rm=T)/n_iter))
cat(sprintf("KM p <= 0.026:              %d (%.0f%%)\n", sum(results$km_p<=0.026,na.rm=T), 100*sum(results$km_p<=0.026,na.rm=T)/n_iter))
cat(sprintf("C-index >= 0.597:           %d (%.0f%%)\n", sum(results$cindex>=0.597,na.rm=T), 100*sum(results$cindex>=0.597,na.rm=T)/n_iter))
cat(sprintf("Iterations with >=3 DEGs:   %d (%.0f%%)\n", sum(results$n_deg>=3,na.rm=T), 100*sum(results$n_deg>=3,na.rm=T)/n_iter))

saveRDS(results, "data/results/circularity_control.rds")
cat("\nSaved: data/results/circularity_control.rds\n")
