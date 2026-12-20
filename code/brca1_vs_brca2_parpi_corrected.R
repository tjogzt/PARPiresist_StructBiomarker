#!/usr/bin/env Rscript
# -------------------------------------------------------------------------
# BRCA1 vs BRCA2 PARP inhibitor sensitivity comparison (corrected).
# Correctly identifies wild-type ('wt') lines and compares PARPi IC50 values.
# -------------------------------------------------------------------------

# cat("=== BRCA1 vs BRCA2 PARPi敏感性比较（修正版）===\n\n")

# suppressPackageStartupMessages({
# library(SummarizedExperiment)
# library(PharmacoGx)
# library(dplyr)
# library(ggplot2)
# })

# set.seed(49)

# 1. Load data
# cat("1. 加载GDSC数据\n")
# gdsc <- readRDS("/Volumes/RESEARCHER4T/GDSC2.rds")
# gdsc <- updateObject(gdsc)

# mol <- slot(gdsc, "molecularProfiles")
# mut_se <- mol$mutation
# mut_mat <- assay(mut_se)

# 2. Correctly identify mutations ("wt" = wild type)
# cat("\n2. 识别BRCA突变细胞系\n")

# brca1_vals <- mut_mat["BRCA1", ]
# brca2_vals <- mut_mat["BRCA2", ]

# wt denotes wild type
# is_wt_b1 <- !is.na(brca1_vals) & brca1_vals == "wt"
# is_wt_b2 <- !is.na(brca2_vals) & brca2_vals == "wt"

# brca1_mut_cells <- names(brca1_vals)[!is_wt_b1]
# brca2_mut_cells <- names(brca2_vals)[!is_wt_b2]

# cat(sprintf("BRCA1突变细胞系: %d\n", length(brca1_mut_cells)))
# cat(sprintf("BRCA2突变细胞系: %d\n", length(brca2_mut_cells)))

# Remove co-mutations
# brca1_only <- setdiff(brca1_mut_cells, brca2_mut_cells)
# brca2_only <- setdiff(brca2_mut_cells, brca1_mut_cells)
# both_mut <- intersect(brca1_mut_cells, brca2_mut_cells)

# cat(sprintf("\n仅BRCA1突变: %d\n", length(brca1_only)))
# cat(sprintf("仅BRCA2突变: %d\n", length(brca2_only)))
# cat(sprintf("两者都突变: %d\n", length(both_mut)))

# Show mutation details
# if (length(brca1_only) > 0) {
# cat("\nBRCA1突变细胞系和突变类型:\n")
# df1 <- data.frame(
# cell_line = brca1_only,
# mutation = brca1_vals[brca1_only],
# stringsAsFactors = FALSE
# )
# print(df1)
# }

# if (length(brca2_only) > 0) {
# cat("\nBRCA2突变细胞系和突变类型:\n")
# df2 <- data.frame(
# cell_line = brca2_only,
# mutation = brca2_vals[brca2_only],
# stringsAsFactors = FALSE
# )
# print(df2)
# }

# 3. Extract PARPi IC50
# cat("\n3. 提取PARPi IC50数据\n")

# ic50 <- summarizeSensitivityProfiles(gdsc, sensitivity.measure = "ic50_recomputed")

# parp_drugs <- c("Olaparib", "Niraparib", "Talazoparib")
# available_parp <- intersect(parp_drugs, rownames(ic50))
# cat(sprintf("可用的PARP抑制剂: %s\n", paste(available_parp, collapse = ", ")))

# 4. Create the analysis dataset
# cat("\n4. 创建分析数据集\n")

# all_results <- list()

# for (drug in available_parp) {
# cat(sprintf("\n%s:\n", drug))
  
# df <- data.frame(
# cell_line = colnames(ic50),
# IC50 = ic50[drug, ],
# stringsAsFactors = FALSE
# ) %>%
# mutate(
# BRCA_status = case_when(
# cell_line %in% brca1_only ~ "BRCA1_mutant",
# cell_line %in% brca2_only ~ "BRCA2_mutant",
# cell_line %in% both_mut ~ "Both_mutant",
# TRUE ~ "Wildtype"
# )
# ) %>%
# filter(!is.na(IC50) & is.finite(IC50) & BRCA_status != "Both_mutant")
  
# cat("  分组统计:\n")
# print(table(df$BRCA_status))
  
# if (length(brca1_only) >= 3 && length(brca2_only) >= 3) {
    # Extract BRCA1 and BRCA2 mutation data
# brca_comp <- df %>%
# filter(BRCA_status %in% c("BRCA1_mutant", "BRCA2_mutant"))
    
    # Summary statistics
# summary_df <- brca_comp %>%
# group_by(BRCA_status) %>%
# summarise(
# n = n(),
# median = median(IC50),
# mean = mean(IC50),
# sd = sd(IC50)
# )
    
# cat("\n  汇总统计:\n")
# print(summary_df)
    
    # Statistical tests
# if (nrow(brca_comp[brca_comp$BRCA_status == "BRCA1_mutant", ]) >= 3 &&
# nrow(brca_comp[brca_comp$BRCA_status == "BRCA2_mutant", ]) >= 3) {
      
# wt <- wilcox.test(IC50 ~ BRCA_status, data = brca_comp)
# cat(sprintf("  Wilcoxon检验p = %.4f\n", wt$p.value))
      
# all_results[[drug]] <- list(
# data = df,
# summary = summary_df,
# p_value = wt$p.value
# )
# }
# }
# }

# 5. Combine analyses across all drugs
# if (length(all_results) > 0) {
# cat("\n=== 5. 所有PARPi综合分析 ===\n")
  
# combined_df <- bind_rows(lapply(names(all_results), function(drug) {
# all_results[[drug]]$data %>% mutate(drug = drug)
# }))
  
  # Plot comparison figures for all drugs
# p <- ggplot(combined_df %>% filter(BRCA_status %in% c("BRCA1_mutant", "BRCA2_mutant")),
# aes(x = drug, y = IC50, fill = BRCA_status)) +
# geom_boxplot(alpha = 0.7, position = position_dodge(0.8)) +
# scale_fill_manual(values = c("BRCA1_mutant" = "#E41A1C", 
# "BRCA2_mutant" = "#FF7F00")) +
# labs(x = "PARP Inhibitor", y = "IC50 (μM)", fill = "BRCA Status") +
# theme_classic(base_size = 7) +
# theme(legend.position = c(0.85, 0.85),
# legend.background = element_blank(),
# legend.text = element_text(size = 6))
  
# cairo_pdf("results/figures/fig_brca1_vs_brca2_parpi_all.pdf",
# width = 120/25.4, height = 85/25.4)
# print(p)
# dev.off()
# cat("✓ 综合比较图已保存\n")
# }

# 6. Literature references
# cat("\n=== 6. 文献参考 ===\n")
# cat("
# 根据文献报道（如GDSC和CCLE研究）:
# - BRCA1和BRCA2突变细胞系都对PARPi敏感
# - 两者敏感性程度相似，都通过合成致死机制
# - 某些研究显示BRCA2突变可能略更敏感，但差异不显著
# - 我们的TCGA-HRD分析也支持两者HRD评分相似
# ")

# Save results
# saveRDS(list(
# brca1_cells = brca1_only,
# brca2_cells = brca2_only,
# results = all_results,
# gdsc_data = combined_df
# ), "data/processed/brca_parpi_sensitivity_results.rds")

# cat("\n✓ 分析完成，结果已保存\n")
