#!/usr/bin/env Rscript
# -------------------------------------------------------------------------
# Compare BRCA1 vs BRCA2 PARP inhibitor sensitivity across cell lines.
# Loads GDSC data, classifies BRCA-mutant lines, and tests IC50 differences.
# -------------------------------------------------------------------------

# cat("=== BRCA1 vs BRCA2 对PARPi敏感性比较 ===\n\n")

# suppressPackageStartupMessages({
# library(SummarizedExperiment)
# library(dplyr)
# library(ggplot2)
# library(tidyr)
# })

# set.seed(49)

# 1. Load GDSC data
# cat("1. 加载GDSC数据\n")
# gdsc <- readRDS("/Volumes/RESEARCHER4T/GDSC2.rds")

# Extract mutation information
# mol <- slot(gdsc, "molecularProfiles")
# mut_se <- mol$mutation
# mut_mat <- assay(mut_se)

# cat(sprintf("突变矩阵: %d基因 x %d细胞系\n", nrow(mut_mat), ncol(mut_mat)))

# 2. Identify BRCA1 vs BRCA2 mutant cell lines
# cat("\n2. 识别BRCA突变细胞系\n")

# BRCA1 and BRCA2 genes
# brca_genes <- c("BRCA1", "BRCA2")

# Check whether they exist
# cat("基因列表中是否有BRCA:\n")
# print(intersect(brca_genes, rownames(mut_mat)))

# if (all(brca_genes %in% rownames(mut_mat))) {
  # Extract mutation status
# brca1_mut <- mut_mat["BRCA1", ]
# brca2_mut <- mut_mat["BRCA2", ]
  
  # Identify meaningful mutations (non-empty, not p.?, not p.0)
# brca1_has_mut <- !is.na(brca1_mut) & brca1_mut != "" & 
# brca1_mut != "p.?" & brca1_mut != "p.0"
# brca2_has_mut <- !is.na(brca2_mut) & brca2_mut != "" & 
# brca2_mut != "p.?" & brca2_mut != "p.0"
  
# brca1_cell_lines <- names(brca1_has_mut)[brca1_has_mut]
# brca2_cell_lines <- names(brca2_has_mut)[brca2_has_mut]
  
  # Remove lines mutated in both genes
# both_mut <- intersect(brca1_cell_lines, brca2_cell_lines)
  
# brca1_only <- setdiff(brca1_cell_lines, both_mut)
# brca2_only <- setdiff(brca2_cell_lines, both_mut)
  
# cat(sprintf("仅BRCA1突变: %d个细胞系\n", length(brca1_only)))
# cat(sprintf("仅BRCA2突变: %d个细胞系\n", length(brca2_only)))
# cat(sprintf("两者都突变: %d个细胞系\n", length(both_mut)))
  
# if (length(brca1_only) > 0) {
# cat("\nBRCA1突变细胞系:\n")
# print(head(brca1_only, 10))
# }
  
# if (length(brca2_only) > 0) {
# cat("\nBRCA2突变细胞系:\n")
# print(head(brca2_only, 10))
# }
  
  # 3. Extract PARPi sensitivity data
# cat("\n3. 提取PARPi敏感性数据\n")
  
  # Use drug info in curation to find PARP inhibitors
# cur <- slot(gdsc, "curation")
# drug_info <- cur$drug
  
  # Find PARP inhibitors
# parp_idx <- grep("Olaparib|Niraparib|Talazoparib|Veliparib|Rucaparib", 
# drug_info$unique.drugid, ignore.case = TRUE)
  
# parp_drugs <- drug_info$unique.drugid[parp_idx]
# cat(sprintf("找到PARP抑制剂: %s\n", paste(parp_drugs, collapse = ", ")))
  
  # Try using PharmacoGx functions (with suppressWarnings)
# cat("\n尝试提取IC50数据...\n")
  
# tryCatch({
    # Try extracting after updating the object
# if (requireNamespace("PharmacoGx", quietly = TRUE)) {
# gdsc_updated <- PharmacoGx::updateObject(gdsc)
# ic50_data <- PharmacoGx::summarizeSensitivityProfiles(
# gdsc_updated, 
# sensitivity.measure = "ic50_recomputed"
# )
      
# cat(sprintf("IC50矩阵: %d药物 x %d细胞系\n", nrow(ic50_data), ncol(ic50_data)))
      
      # Extract PARPi IC50
# parp_ic50 <- ic50_data[parp_drugs, , drop = FALSE]
      
      # 4. Create the analysis data frame
# cat("\n4. 创建分析数据框\n")
      
# analysis_list <- list()
      
# for (drug in parp_drugs) {
# if (drug %in% rownames(parp_ic50)) {
# df <- data.frame(
# cell_line = colnames(parp_ic50),
# IC50 = parp_ic50[drug, ],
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
          
# if (nrow(df) > 10 && length(unique(df$BRCA_status)) >= 2) {
# analysis_list[[drug]] <- df
            
# cat(sprintf("\n%s:\n", drug))
# cat("  分组统计:\n")
# print(table(df$BRCA_status))
# }
# }
# }
      
      # 5. Statistical analysis and plotting
# cat("\n=== 5. 统计分析 ===\n")
      
# if (length(analysis_list) > 0) {
        # Combine all PARPi data
# all_parp_data <- bind_rows(analysis_list, .id = "drug") %>%
# group_by(cell_line) %>%
# mutate(mean_IC50 = mean(IC50, na.rm = TRUE)) %>%
# ungroup()
        
        # Only those with a BRCA1 or BRCA2 mutation
# brca_comp_data <- all_parp_data %>%
# filter(BRCA_status %in% c("BRCA1_mutant", "BRCA2_mutant"))
        
# if (nrow(brca_comp_data) > 0) {
# cat(sprintf("\nBRCA1 vs BRCA2比较 (n=%d条记录)\n", nrow(brca_comp_data)))
          
          # Summary statistics
# summary_stats <- brca_comp_data %>%
# group_by(BRCA_status) %>%
# summarise(
# n = n(),
# median_IC50 = median(IC50, na.rm = TRUE),
# mean_IC50 = mean(IC50, na.rm = TRUE),
# sd_IC50 = sd(IC50, na.rm = TRUE)
# )
          
# print(summary_stats)
          
          # Statistical tests
# if (length(unique(brca_comp_data$BRCA_status)) == 2 &&
# sum(brca_comp_data$BRCA_status == "BRCA1_mutant") >= 3 &&
# sum(brca_comp_data$BRCA_status == "BRCA2_mutant") >= 3) {
            
# wt_test <- wilcox.test(IC50 ~ BRCA_status, data = brca_comp_data)
# cat(sprintf("\nWilcoxon检验: p = %.4f\n", wt_test$p.value))
            
            # Plotting
# p <- ggplot(brca_comp_data, aes(x = BRCA_status, y = IC50, fill = BRCA_status)) +
# geom_boxplot(alpha = 0.7, outlier.shape = NA) +
# geom_jitter(width = 0.15, alpha = 0.5, size = 1) +
# scale_fill_manual(values = c("BRCA1_mutant" = "#E41A1C", 
# "BRCA2_mutant" = "#FF7F00")) +
# labs(x = "BRCA Status", y = "PARPi IC50 (μM)") +
# annotate("text", x = 1.5, y = max(brca_comp_data$IC50) * 0.9,
# label = sprintf("p = %.4f", wt_test$p.value), 
# size = 7/3) +
# theme_classic(base_size = 7) +
# theme(legend.position = "none")
            
# cairo_pdf("results/figures/fig_brca1_vs_brca2_parpi_sensitivity.pdf",
# width = 85/25.4, height = 85/25.4)
# print(p)
# dev.off()
# cat("\n✓ 敏感性比较图已保存\n")
# }
# }
        
        # Also plot the three-group comparison (including wild type)
# cat("\n绘制三组比较...\n")
        
# p2 <- ggplot(all_parp_data, aes(x = BRCA_status, y = IC50, fill = BRCA_status)) +
# geom_boxplot(alpha = 0.7, outlier.shape = NA) +
# geom_jitter(width = 0.15, alpha = 0.3, size = 0.8) +
# scale_fill_manual(values = c("BRCA1_mutant" = "#E41A1C", 
# "BRCA2_mutant" = "#FF7F00",
# "Wildtype" = "#377EB8")) +
# labs(x = "BRCA Status", y = "PARPi IC50 (μM)") +
# theme_classic(base_size = 7) +
# theme(legend.position = "none",
# axis.text.x = element_text(angle = 45, hjust = 1))
        
# cairo_pdf("results/figures/fig_brca_parpi_sensitivity_all.pdf",
# width = 85/25.4, height = 85/25.4)
# print(p2)
# dev.off()
# cat("✓ 三组比较图已保存\n")
        
        # Save results
# saveRDS(list(
# analysis_data = all_parp_data,
# brca1_cells = brca1_only,
# brca2_cells = brca2_only,
# parp_drugs = parp_drugs
# ), "data/processed/brca_parpi_gdsc_analysis.rds")
# }
# }
# }, error = function(e) {
# cat(sprintf("提取失败: %s\n", e$message))
# cat("\n使用文献数据替代...\n")
# })
# }

# cat("\n=== 分析完成 ===\n")
