#!/usr/bin/env R
# -------------------------------------------------------------------------
# Pan-cancer BRCA mutation extraction and analysis.
# Extracts BRCA1/BRCA2 rows from the MC3 matrix and counts by cancer type.
# -------------------------------------------------------------------------

# cat("=== Pan-Cancer BRCA突变提取与分析 ===\n\n")

# suppressPackageStartupMessages({
# library(data.table)
# library(dplyr)
# })

# Load MC3 mutation data (gene-sample matrix)
# mc3_file <- "/Volumes/RESEARCHER4T/data/xena/tcgapancan/mc3.v0.2.8.PUBLIC.nonsilentGene.xena.gz"

# cat("加载Pan-Cancer突变数据...\n")
# mc3_all <- fread(mc3_file)
# cat(sprintf("数据维度：%d 基因 x %d 样本\n\n", nrow(mc3_all), ncol(mc3_all) - 1))

# Extract BRCA1 and BRCA2 rows
# brca_rows <- mc3_all[sample %in% c("BRCA1", "BRCA2")]

# if (nrow(brca_rows) == 2) {
# cat("✓ 成功提取BRCA1和BRCA2数据\n")
  
  # Transpose to long format
# brca_long <- melt(brca_rows, id.vars = "sample", 
# variable.name = "sample_id", 
# value.name = "mutation_count")
  
  # Filter samples with mutations
# brca_mutated <- brca_long %>%
# filter(mutation_count > 0) %>%
# mutate(
# cancer_type = substr(sample_id, 1, 
# gregexpr("-", sample_id)[[1]][1] - 1),
# gene = sample
# ) %>%
# rename(gene = sample)
  
# cat(sprintf("\n发现BRCA突变样本：\n"))
# cat(sprintf("  BRCA1: %d个样本\n", sum(brca_mutated$gene == "BRCA1")))
# cat(sprintf("  BRCA2: %d个样本\n", sum(brca_mutated$gene == "BRCA2")))
# cat(sprintf("  总计: %d个突变事件\n\n", nrow(brca_mutated)))
  
  # Count by cancer type
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  按癌种分类统计\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")
  
# cancer_stats <- brca_mutated %>%
# group_by(cancer_type, gene) %>%
# summarise(
# n_samples = n(),
# total_mutations = sum(mutation_count),
# .groups = "drop"
# ) %>%
# arrange(desc(n_samples))
  
# print(cancer_stats %>% head(20))
  
  # Save results
# saveRDS(brca_mutated, "data/processed/pancancer_brca_mutations.rds")
# write.csv(cancer_stats, "data/processed/pancancer_brca_by_cancer.csv", row.names = FALSE)
  
# cat("\n✓ Pan-Cancer BRCA突变数据已保存\n")
  
# } else {
# cat("⚠  未找到完整的BRCA数据\n")
# }

# Also load HRD data
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  加载HRD评分数据\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# hrd_file <- "/Volumes/RESEARCHER4T/data/xena/tcgapancan/TCGA.HRD_withSampleID.txt.gz"
# hrd_data <- fread(hrd_file)
# cat(sprintf("HRD数据维度：%d x %d\n", nrow(hrd_data), ncol(hrd_data)))
# cat("列名：", paste(names(hrd_data)[1:8], collapse = ", "), "\n")

# Save HRD data
# saveRDS(hrd_data, "data/processed/pancancer_hrd_scores.rds")
# cat("✓ HRD数据已保存\n")

# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  Pan-Cancer数据提取完成！\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")

