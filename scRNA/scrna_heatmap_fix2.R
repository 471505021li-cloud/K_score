library(Seurat)
library(pheatmap)
library(svglite)
setwd("C:/Users/Administrator/Documents/CR-score")

epi <- readRDS("pipeline_clean_s1s6/scRNA/epi_final.rds")

cr_genes <- c("HDAC1","HDAC2","HDAC3","HDAC5","HDAC6","HDAC7","HDAC8","HDAC9",
              "HDAC10","HDAC11","CREBBP","EP300","GTF3C1","KAT2A","KAT2B","KAT5",
              "KAT6A","KAT6B","KAT7","KAT8","CLOCK","INO80","RUVBL1","RUVBL2","ACTR5","ACTR8")
cr_avail <- intersect(cr_genes, rownames(epi))

cr_expr <- LayerData(epi, assay="RNA", layer="data")[cr_avail, ]
cr_cor <- cor(t(as.matrix(cr_expr)), method="pearson")

palette <- colorRampPalette(c("#3366CC","white","#CC3333"))(100)
brks <- seq(-0.5, 0.5, length.out=101)
title_main <- sprintf("CR Gene Co-expression in ESCC Epithelial Cells (n=%d)", ncol(epi))

# Approach 1: pheatmap direct to file (PNG)
pheatmap(cr_cor,
         clustering_method="ward.D2",
         color=palette, breaks=brks, fontsize=9,
         main=title_main, silent=TRUE,
         filename="pipeline_clean_s1s6/figures_v3/scRNA_CR_correlation_heatmap.png",
         width=11, height=9)

# Approach 2: Capture grid object, draw on svglite
hm <- pheatmap(cr_cor,
               clustering_method="ward.D2",
               color=palette, breaks=brks, fontsize=9,
               main=title_main, silent=TRUE)

svglite("pipeline_clean_s1s6/figures_v3/scRNA_CR_correlation_heatmap.svg", width=11, height=9)
grid::grid.newpage()
grid::grid.draw(hm$gtable)
dev.off()

cat(sprintf("Heatmap saved. SVG: %s\n",
            file.exists("pipeline_clean_s1s6/figures_v3/scRNA_CR_correlation_heatmap.svg")))
