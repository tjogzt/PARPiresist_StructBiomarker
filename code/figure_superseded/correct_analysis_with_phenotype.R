#!/usr/bin/env R
# -------------------------------------------------------------------------
# Correct cancer type annotation using the TCGA phenotype file.
# Merges mutation data with sample-level cancer type annotations.
# -------------------------------------------------------------------------

# cat("=== 使用Phenotype文件正确注释癌种 ===\n\n")

# library(data.table)
# library(dplyr)

# Load TCGA phenotype annotations
# phenotype_file <- "/Volumes/RESEARCHER4T/data/xena/tcgapancan/TCGA_phenotype_denseDataOnlyDownload.tsv.gz"

# cat("加载TCGA phenotype数据...\n")
# phenotype <- fread(phenotype_file)

# cat(sprintf("Phenotype数据维度：%d x %d\n\n", nrow(phenotype), ncol(phenotype)))
# cat("列名：\n")
# print(names(phenotype))
# cat("\n前几行：\n")
# print(head(phenotype))

# Check the _primary_disease column
# if ("_primary_disease" %in% names(phenotype)) {
# cat("\n癌症类型统计：\n")
# disease_stats <- phenotype %>%
# group_by(`_primary_disease`) %>%
# summarise(n = n(), .groups = "drop") %>%
# arrange(desc(n))
  
# print(disease_stats)
# cat(sprintf("\n癌种总数：%d个\n", nrow(disease_stats)))
# }

# Load mutation data and merge
# brca_mut <- readRDS("data/processed/pancancer_brca_all_mutations.rds")

# Match sample IDs
# cat("\n匹配样本与癌种信息...\n")
# brca_annotated <- brca_mut %>%
# left_join(
# phenotype %>% select(sample, `_primary_disease`),
# by = c("sample" = "sample")
# )

# Extract mutations with cancer type information
# brca_with_cancer <- brca_annotated %>%
# filter(!is.na(`_primary_disease`))

# cat(sprintf("\n成功匹配癌种的突变：%d条\n", nrow(brca_with_cancer)))

# if (nrow(brca_with_cancer) > 0) {
# cat("\n按癌种统计BRCA突变：\n")
# cancer_dist <- brca_with_cancer %>%
# group_by(`_primary_disease`, gene) %>%
# summarise(
# n_mutations = n(),
# n_samples = n_distinct(sample),
# .groups = "drop"
# ) %>%
# arrange(desc(n_mutations))
  
# print(cancer_dist)
  
# cat(sprintf("\n涉及的癌种数：%d个\n", n_distinct(brca_with_cancer$`_primary_disease`)))
# cat(sprintf("涉及的样本数：%d个\n", n_distinct(brca_with_cancer$sample)))
  
  # Save the corrected data
# saveRDS(brca_with_cancer, "data/processed/pancancer_brca_corrected.rds")
# write.csv(cancer_dist, "data/processed/pancancer_cancer_distribution_corrected.csv", row.names = FALSE)
  
# cat("\n✓ 修正后的数据已保存\n")
# }

