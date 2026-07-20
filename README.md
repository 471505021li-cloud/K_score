# CR-Score: A Chromatin Regulator Module Marks the Progenitor Layer of Epithelial Differentiation in Squamous Cell Carcinomas

## Repository Structure

```
.
??? pipeline/                 # Core analysis pipeline (step1-6)
?   ??? step1_preprocess.R    # SCH expression preprocessing
?   ??? step2_ssgsea.R        # ssGSEA category scoring
?   ??? step3_cox_screen.R    # Univariate Cox regression
?   ??? step4_consensus_cluster.R  # ConsensusClusterPlus (K=2)
?   ??? step5_limma_deg.R     # limma DEG between clusters
?   ??? step5b_k2_degs.R      # K=2 DEGs for GO enrichment
?   ??? step6_lasso_crscore.R # LASSO-Cox CRScore construction
?   ??? step6b_stage_adjusted.R   # Stage-adjusted Cox
?
??? cross_cohort/             # Cross-cohort validation
?   ??? save_cor_results.R    # Per-gene CR-keratinization correlations
?   ??? add_tcga_crosscohort.R    # TCGA-ESCC cohort integration
?   ??? cross_cohort_8cohort.R    # 6-cohort Fisher meta-analysis
?   ??? pan_squamous_validation.R # HNSC/CESC/LUSC pan-SCC check
?
??? validation/               # Validation & sensitivity controls
?   ??? gse53622_validation.R # GSE53622 external validation
?   ??? gse44021_validation.R # GSE44021 external validation
?   ??? gse130078_validation.R    # GSE130078 external validation
?   ??? purity_analysis.R     # Partial correlation + variance partitioning
?   ??? circularity_control.R # 100 random gene-set pipeline
?   ??? fig5.R                # CRScore forest plot (GSE53624)
?
??? scRNA/                    # Single-cell RNA-seq analysis
?   ??? patch_figures.R       # Fig5 composite assembly
?   ??? fig5A_5B_labels_fix.R # TCGA scatter + SCH boxplot
?   ??? fig5c_fix.R           # scRNA violin plot
?   ??? fig4_6_labels_fix.R   # Fig4-6 label alignment
?
??? MASTER_STATISTICS.md      # Complete statistical record
??? step6_clean_formula.txt   # CRScore formula (4 genes)
```

## Data Sources

| Cohort | Accession | Platform | n | Use |
|--------|-----------|----------|---|-----|
| SCH | GSA: PRJCA004501 | RNA-seq | 155 | Training + discovery |
| TCGA-ESCC | UCSC Xena: TCGA-ESCA | RNA-seq | 72/81 | Cross-cohort validation |
| GSE53624 | GEO: GSE53624 | Microarray | 117 | CRScore validation |
| GSE53622 | GEO: GSE53622 | Microarray | 60 | Cross-cohort |
| GSE44021 | GEO: GSE44021 | Microarray | 113 | Cross-cohort |
| GSE130078 | GEO: GSE130078 | RNA-seq | 23 | Cross-cohort |
| HNSC | UCSC Xena: TCGA-HNSC | RNA-seq | 515 | Cross-cancer |
| CESC | UCSC Xena: TCGA-CESC | RNA-seq | 294 | Cross-cancer |
| LUSC | UCSC Xena: TCGA-LUSC | RNA-seq | 484 | Cross-cancer |
| ESAD | UCSC Xena: TCGA-ESCA | RNA-seq | 97 | Negative control |
| scRNA | GEO: GSE188900 | 10x Genomics | 10,374 cells | Epithelial modules |

## Environment

- **Bulk transcriptomics**: R 4.1.2 (see MASTER_STATISTICS.md for full sessionInfo)
- **Single-cell**: R 4.6.0, Seurat v5
- **Key packages**: survival 3.5.5, ConsensusClusterPlus 1.58.0, limma 3.50.3, glmnet 4.1.7

## Reproducibility

All random seeds are fixed at `set.seed(123)` or specified in individual scripts. Cross-referenced statistics are documented in `MASTER_STATISTICS.md`.
