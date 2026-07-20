library(Seurat)
setwd("C:/Users/Administrator/Documents/CR-score")
merged <- readRDS("pipeline_clean_s1s6/scRNA/merged_final.rds")

# Debug: check seurat_clusters
sc <- merged[["seurat_clusters"]][,1]
cat("Type:", class(sc), "\n")
cat("First few:", head(as.character(sc)), "\n")
cat("Levels:", head(levels(sc)), "\n")

# Create cluster_char
cluster_char <- gsub("^g", "", as.character(sc))
cat("cluster_char first few:", head(cluster_char), "\n")
cat("unique:", head(unique(cluster_char)), "\n")

# Test with the selected clusters
epi_clusters <- c("0","4","10","17","18","25")
cat("Test %in%:", head(cluster_char %in% epi_clusters), "\n")
cat("Sum TRUE:", sum(cluster_char %in% epi_clusters), "\n")

# Direct assignment
merged$cell_type <- ifelse(cluster_char %in% epi_clusters, "Epithelial", "Non_epithelial")
cat(sprintf("Epithelial: %d | Non-epithelial: %d\n",
            sum(merged$cell_type == "Epithelial"),
            sum(merged$cell_type != "Epithelial")))
