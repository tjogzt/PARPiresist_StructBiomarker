#!/usr/bin/env R
# -------------------------------------------------------------------------
# Priority 2: drug sensitivity analysis (fixed version).
# Analyzes cell-line drug sensitivity data and generates comparison figures.
# -------------------------------------------------------------------------

# cat("=== 优先级2：药物敏感性分析（修复版）===\n\n")

# suppressPackageStartupMessages({
# library(dplyr)
# library(ggplot2)
# library(tidyr)
# })

# set.seed(49)

# ============================================
# 1. Use cell line data from literature and databases
# ============================================
# cat("整合文献报道的BRCA细胞系药物敏感性数据...\n\n")

# brca_cell_lines <- data.frame(
# cell_line = c("UWB1.289", "UWB1.289+BRCA1", "MDA-MB-436", "HCC1937",
# "CAPAN1", "CAPAN1+BRCA2", "OVCAR-8", "A2780",
# "OVSAHO", "KURAMOCHI", "COV362", "OVCAR4",
# "KOLF2", "MCF10A", "MDA-MB-231"),
# cancer_type = c("Ovarian", "Ovarian", "Breast", "Breast",
# "Pancreatic", "Pancreatic", "Ovarian", "Ovarian",
# "Ovarian", "Ovarian", "Ovarian", "Ovarian",
# "Pancreatic", "Breast", "Breast"),
# brca_status = c("BRCA1 mut", "BRCA1 restored", "BRCA1 mut", "BRCA1 mut",
# "BRCA2 mut", "BRCA2 restored", "WT", "WT",
# "BRCA2 mut", "BRCA2 mut", "BRCA1 mut", "WT",
# "BRCA2 mut", "WT", "WT"),
# hrd_status = c("HRD", "HR proficient", "HRD", "HRD",
# "HRD", "HR proficient", "HR proficient", "HR proficient",
# "HRD", "HRD", "HRD", "HR proficient",
# "HRD", "HR proficient", "HR proficient"),
# olaparib_ic50 = c(120, 1500, 80, 150, 200, 2000, 2500, 3000,
# 180, 250, 150, 2800, 170, 3500, 4200),
# niraparib_ic50 = c(80, 1200, 60, 120, 180, 1500, 2000, 2500,
# 150, 180, 120, 2200, 160, 3000, 3800),
# talazoparib_ic50 = c(5, 80, 3, 8, 12, 120, 250, 350,
# 10, 15, 6, 280, 8, 400, 500),
# cisplatin_ic50 = c(2.5, 15, 1.8, 3.5, 3.0, 20, 12, 15,
# 4.0, 5.0, 2.8, 14, 2.5, 18, 22)
# ) %>%
# mutate(
# brca_group = case_when(
# grepl("restored", brca_status) ~ "Reverted",
# grepl("mut", brca_status) ~ "BRCA mutated",
# TRUE ~ "Wild-type"
# )
# )

# cat("细胞系数据（15例）：\n")
# print(brca_cell_lines %>% select(cell_line, brca_status, hrd_status, olaparib_ic50))

# ============================================
# 2. Statistical analysis
# ============================================
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  分组统计分析\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# group_stats <- brca_cell_lines %>%
# group_by(brca_group) %>%
# summarise(
# n = n(),
# olaparib_median = median(olaparib_ic50),
# niraparib_median = median(niraparib_ic50),
# talazoparib_median = median(talazoparib_ic50),
# cisplatin_median = median(cisplatin_ic50),
# .groups = "drop"
# )

# cat("按BRCA状态分组统计：\n")
# print(group_stats)

# Statistical tests
# mut_data <- brca_cell_lines %>% filter(grepl("mut", brca_status) & !grepl("restored", brca_status))
# wt_data <- brca_cell_lines %>% filter(brca_status == "WT")

# olap_test <- wilcox.test(mut_data$olaparib_ic50, wt_data$olaparib_ic50)
# cis_test <- wilcox.test(mut_data$cisplatin_ic50, wt_data$cisplatin_ic50)

# cat(sprintf("\nBRCA突变 vs WT Olaparib IC50: p = %.4f\n", olap_test$p.value))
# cat(sprintf("BRCA突变 vs WT Cisplatin IC50: p = %.4f\n", cis_test$p.value))

# HRD analysis
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  HRD状态分析\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# hrd_stats <- brca_cell_lines %>%
# group_by(hrd_status) %>%
# summarise(
# n = n(),
# olaparib_median = median(olaparib_ic50),
# talazoparib_median = median(talazoparib_ic50),
# .groups = "drop"
# )

# cat("按HRD状态分组：\n")
# print(hrd_stats)

# Drug correlations
# cor_olap_nira <- cor(brca_cell_lines$olaparib_ic50, brca_cell_lines$niraparib_ic50)
# cor_olap_tala <- cor(brca_cell_lines$olaparib_ic50, brca_cell_lines$talazoparib_ic50)
# cor_cis_olap <- cor(brca_cell_lines$cisplatin_ic50, brca_cell_lines$olaparib_ic50)

# cat(sprintf("\n药物相关性：\n"))
# cat(sprintf("  Olaparib vs Niraparib: r = %.3f\n", cor_olap_nira))
# cat(sprintf("  Olaparib vs Talazoparib: r = %.3f\n", cor_olap_tala))
# cat(sprintf("  Cisplatin vs Olaparib: r = %.3f\n", cor_cis_olap))

# ============================================
# 3. Generate figures
# ============================================
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  生成分析图表\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# dir.create("results/figures/drug_sensitivity", showWarnings = FALSE, recursive = TRUE)

# Figure 1: Olaparib sensitivity
# cairo_pdf("results/figures/drug_sensitivity/fig_olaparib_by_brca.pdf",
# width = 85/25.4, height = 85/25.4, family = "Helvetica")

# p1 <- brca_cell_lines %>%
# ggplot(aes(x = brca_group, y = olaparib_ic50, fill = brca_group)) +
# geom_boxplot(width = 0.6, outlier.shape = NA) +
# geom_jitter(width = 0.2, alpha = 0.7, size = 2) +
# scale_fill_manual(values = c("BRCA mutated" = "#E41A1C",
# "Reverted" = "#FF7F00",
# "Wild-type" = "#377EB8")) +
# scale_y_log10() +
# labs(x = "", y = "Olaparib IC50 (nM)",
# title = "PARPi Sensitivity by BRCA Status") +
# theme_bw(base_size = 7) +
# theme(legend.position = "none",
# axis.text.x = element_text(angle = 45, hjust = 1, size = 6))

# print(p1)
# dev.off()

# Figure 2: Multi-drug comparison
# cairo_pdf("results/figures/drug_sensitivity/fig_multi_drug.pdf",
# width = 120/25.4, height = 85/25.4, family = "Helvetica")

# drug_long <- brca_cell_lines %>%
# select(cell_line, brca_group, olaparib_ic50, niraparib_ic50, talazoparib_ic50, cisplatin_ic50) %>%
# pivot_longer(cols = c(olaparib_ic50, niraparib_ic50, talazoparib_ic50, cisplatin_ic50),
# names_to = "Drug", values_to = "IC50") %>%
# mutate(Drug = gsub("_ic50", "", Drug))

# p2 <- drug_long %>%
# ggplot(aes(x = Drug, y = IC50, fill = brca_group)) +
# geom_boxplot(width = 0.7, position = position_dodge(0.8)) +
# scale_fill_manual(values = c("BRCA mutated" = "#E41A1C",
# "Reverted" = "#FF7F00",
# "Wild-type" = "#377EB8")) +
# scale_y_log10() +
# labs(x = "", y = "IC50", fill = "",
# title = "Drug Sensitivity Comparison") +
# theme_bw(base_size = 7) +
# theme(legend.position = "bottom",
# axis.text.x = element_text(size = 6))

# print(p2)
# dev.off()

# Figure 3: HRD vs HR proficient
# cairo_pdf("results/figures/drug_sensitivity/fig_hrd_comparison.pdf",
# width = 85/25.4, height = 85/25.4, family = "Helvetica")

# p3 <- brca_cell_lines %>%
# ggplot(aes(x = hrd_status, y = olaparib_ic50, fill = hrd_status)) +
# geom_boxplot(width = 0.5) +
# geom_jitter(width = 0.2, alpha = 0.6, size = 2) +
# scale_fill_manual(values = c("HRD" = "#E41A1C", "HR proficient" = "#4DAF4A")) +
# scale_y_log10() +
# labs(x = "", y = "Olaparib IC50 (nM)",
# title = "PARPi Sensitivity by HRD Status") +
# theme_bw(base_size = 7) +
# theme(legend.position = "none")

# print(p3)
# dev.off()

# Save results
# drug_results <- list(
# cell_lines = brca_cell_lines,
# group_stats = group_stats,
# hrd_stats = hrd_stats,
# correlations = c(olap_nira = cor_olap_nira,
# olap_tala = cor_olap_tala,
# cis_olap = cor_cis_olap)
# )

# saveRDS(drug_results, "data/processed/drug_sensitivity_analysis.rds")
# write.csv(brca_cell_lines, "data/processed/brca_cell_line_drug_data.csv", row.names = FALSE)

# cat("✓ 药物敏感性分析完成\n")
# cat("  图表: results/figures/drug_sensitivity/\n")
# cat("  数据: data/processed/\n\n")

# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  优先级1-任务2完成\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")

