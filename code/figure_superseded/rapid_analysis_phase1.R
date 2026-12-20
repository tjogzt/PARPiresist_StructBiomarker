#!/usr/bin/env Rscript
# -------------------------------------------------------------------------
# Rapid analysis Phase 1.
# Extracts missense mutations and prepares FoldX batch-prediction inputs.
# -------------------------------------------------------------------------

# cat("=== 快速分析补充计划 - Phase 1 ===\n\n")
# cat("目标：快速补充提案中的关键缺失\n")
# cat("时间：每个模块1-2天\n")
# cat("优先级：大规模预测 > PPI > PARP1 > 回复突变\n\n")

# ============================================
# Module 1: Large-scale mutation prediction (highest priority)
# ============================================
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  模块1：TCGA-OV BRCA所有错义突变预测\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# suppressPackageStartupMessages({
# library(dplyr)
# library(readr)
# })

# Step 1: Extract all missense mutations
# cat("步骤1：提取TCGA-OV所有BRCA错义突变...\n")

# Check MAF files
# maf_files <- list.files("data/raw/somatic_mutations", pattern = ".*\\.maf.*", 
# full.names = TRUE, recursive = TRUE)

# if (length(maf_files) > 0) {
# cat(sprintf("找到%d个MAF文件\n", length(maf_files)))
  
  # Read MAF
# maf <- read_tsv(maf_files[1], comment = "#", show_col_types = FALSE)
  
  # Extract BRCA missense mutations
# brca_missense <- maf %>%
# filter(Hugo_Symbol %in% c("BRCA1", "BRCA2")) %>%
# filter(Variant_Classification == "Missense_Mutation") %>%
# select(Hugo_Symbol, HGVSp_Short, Tumor_Sample_Barcode, 
# Variant_Classification, SwissProt_entry_name) %>%
# distinct()
  
# cat(sprintf("\n找到BRCA错义突变：%d条\n", nrow(brca_missense)))
# cat("按基因分布：\n")
# print(table(brca_missense$Hugo_Symbol))
  
  # Save the mutation list
# saveRDS(brca_missense, "data/processed/brca_all_missense_mutations.rds")
  
  # Step 2: Generate FoldX input files
# cat("\n步骤2：生成FoldX预测列表...\n")
  
  # Extract unique mutations
# unique_mutations <- brca_missense %>%
# group_by(Hugo_Symbol, HGVSp_Short) %>%
# summarise(count = n(), .groups = "drop") %>%
# arrange(desc(count))
  
# cat(sprintf("唯一错义突变数：%d\n", nrow(unique_mutations)))
  
  # Show the mutation list
# cat("\n突变列表（前20个）：\n")
# print(head(unique_mutations, 20))
  
  # Save
# write.csv(unique_mutations, 
# "data/processed/brca_missense_for_prediction.csv",
# row.names = FALSE)
  
# cat("\n✓ 突变列表已保存\n")
  
# } else {
# cat("未找到MAF文件，使用已处理数据\n")
  
  # Use existing data
# brca_mutations <- readRDS("data/processed/brca_mutations_annotated_real.rds")
  
# brca_missense <- brca_mutations %>%
# filter(Variant_Classification == "Missense_Mutation") %>%
# select(Hugo_Symbol, HGVSp_Short, case_id) %>%
# distinct()
  
# cat(sprintf("从已处理数据找到%d个错义突变\n", nrow(brca_missense)))
# }

# ============================================
# Step 3: Prepare FoldX batch prediction
# ============================================
# cat("\n步骤3：准备FoldX批量预测脚本...\n")

# Generate prediction commands for each gene
# foldx_template <- "
# FoldX batch prediction script
# Usage: foldx --command=BuildModel --pdb=BRCA1.pdb --mutant-file=individual_list.txt

# individual_list.txt format (one mutation per line):
# WT AA, Position, Mutant AA
# Example: W,1837,L

# For BRCA1:
# "

# Generate the mutation list file brca1
# brca1_muts <- unique_mutations %>%
# filter(Hugo_Symbol == "BRCA1") %>%
# mutate(
# position = as.numeric(gsub("p\\.[A-Z]([0-9]+)[A-Z]", "\\1", HGVSp_Short)),
# wt_aa = gsub("p\\.([A-Z])[0-9]+[A-Z]", "\\1", HGVSp_Short),
# mut_aa = gsub("p\\.[A-Z][0-9]+([A-Z])", "\\1", HGVSp_Short),
# foldx_format = sprintf("%s,%d,%s", wt_aa, position, mut_aa)
# ) %>%
# filter(!is.na(position)) %>%
# pull(foldx_format)

# if (length(brca1_muts) > 0) {
# writeLines(brca1_muts, "data/processed/foldx_brca1_individual_list.txt")
# cat(sprintf("生成BRCA1突变列表：%d个\n", length(brca1_muts)))
# }

# BRCA2
# brca2_muts <- unique_mutations %>%
# filter(Hugo_Symbol == "BRCA2") %>%
# mutate(
# position = as.numeric(gsub("p\\.[A-Z]([0-9]+)[A-Z]", "\\1", HGVSp_Short)),
# wt_aa = gsub("p\\.([A-Z])[0-9]+[A-Z]", "\\1", HGVSp_Short),
# mut_aa = gsub("p\\.[A-Z][0-9]+([A-Z])", "\\1", HGVSp_Short),
# foldx_format = sprintf("%s,%d,%s", wt_aa, position, mut_aa)
# ) %>%
# filter(!is.na(position)) %>%
# pull(foldx_format)

# if (length(brca2_muts) > 0) {
# writeLines(brca2_muts, "data/processed/foldx_brca2_individual_list.txt")
# cat(sprintf("生成BRCA2突变列表：%d个\n", length(brca2_muts)))
# }

# ============================================
# Summary
# ============================================
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  模块1完成摘要\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# cat("✓ 已提取TCGA-OV BRCA所有错义突变\n")
# cat("✓ 已生成FoldX批量预测列表\n")
# cat("✓ 文件已保存到data/processed/\n\n")

# cat("下一步：\n")
# cat("1. 运行FoldX批量预测（需要1-2小时）\n")
# cat("2. 或使用已有的17个突变结果进行初步分析\n")
# cat("3. 继续模块2：PPI分析\n\n")

