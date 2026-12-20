#!/usr/bin/env Rscript
# -------------------------------------------------------------------------
# Create the final publication-grade figures.
# Reloads analysis data, runs statistics, and produces HRD vs BRCA panels.
# -------------------------------------------------------------------------

# cat("=== 创建最终发表级图表 ===\n\n")

# suppressPackageStartupMessages({
# library(ggplot2)
# library(dplyr)
# library(cowplot)
# })

# set.seed(49)

# 1. Reload data
# cat("1. 加载数据\n")
# hrd_clinical <- readRDS("data/processed/tcga_ov_clinical_hrd_merged.rds")
# clinical_brca <- readRDS("data/processed/clinical_with_tp53_status.rds")

# Simplified merge
# hrd_clinical$patientID <- hrd_clinical$patientID

# brca_status <- clinical_brca %>%
# select(bcr_patient_barcode, brca_status) %>%
# rename(patientID = bcr_patient_barcode) %>%
# distinct()

# hrd_df <- hrd_clinical %>%
# left_join(brca_status, by = "patientID") %>%
# mutate(
# BRCA_status = ifelse(grepl("mutant", brca_status, ignore.case = TRUE), "Mutant", "Wildtype"),
# OS_days = ifelse(!is.na(days_to_death) & as.numeric(days_to_death) > 0,
# as.numeric(days_to_death), as.numeric(days_to_last_followup))
# ) %>%
# filter(!is.na(HRD) & !is.na(OS_days) & OS_days > 0)

# cat(sprintf("样本数: %d\n", nrow(hrd_df)))
# cat("BRCA状态分布:\n")
# print(table(hrd_df$BRCA_status))

# 2. Statistical analysis
# cat("\n2. 统计分析\n")
# wt_test <- wilcox.test(HRD ~ BRCA_status, data = hrd_df)
# cat(sprintf("BRCA vs HRD: p = %.4f\n", wt_test$p.value))

# cat(sprintf("BRCA突变HRD中位数: %.1f\n", 
# median(hrd_df$HRD[hrd_df$BRCA_status == "Mutant"])))
# cat(sprintf("BRCA野生HRD中位数: %.1f\n", 
# median(hrd_df$HRD[hrd_df$BRCA_status == "Wildtype"])))

# 3. Create figures
# cat("\n3. 创建图表\n")

# Figure A: HRD vs BRCA
# p1 <- ggplot(hrd_df, aes(x = BRCA_status, y = HRD, fill = BRCA_status)) +
# geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.6) +
# geom_jitter(width = 0.15, alpha = 0.3, size = 0.8) +
# scale_fill_manual(values = c("Mutant" = "#E41A1C", "Wildtype" = "#377EB8")) +
# annotate("text", x = 1.5, y = max(hrd_df$HRD) * 0.95, 
# label = sprintf("p = %.4f", wt_test$p.value), size = 7/3, hjust = 0.5) +
# labs(x = "BRCA Status", y = "HRD Score") +
# theme_classic(base_size = 7) +
# theme(legend.position = "none",
# plot.title = element_text(hjust = 0.5, size = 8, face = "bold")) +
# ggtitle("A")

# Figure B: HRD distribution
# p2 <- ggplot(hrd_df, aes(x = HRD)) +
# geom_histogram(bins = 30, fill = "steelblue", alpha = 0.7, color = "black", linewidth = 0.3) +
# geom_vline(xintercept = 42, linetype = "dashed", color = "red", linewidth = 0.5) +
# annotate("text", x = 50, y = Inf, vjust = 2, 
# label = sprintf("HRD ≥ 42 (n=%d, %.1f%%)", 
# sum(hrd_df$HRD >= 42),
# 100*sum(hrd_df$HRD >= 42)/nrow(hrd_df)), 
# size = 7/3, color = "red") +
# labs(x = "HRD Score", y = "Number of Patients") +
# theme_classic(base_size = 7) +
# theme(plot.title = element_text(hjust = 0.5, size = 8, face = "bold")) +
# ggtitle("B")

# Combine
# combined <- plot_grid(p1, p2, nrow = 1, rel_widths = c(1, 1.2))

# cairo_pdf("results/figures/fig_final_publication.pdf",
# width = 180/25.4, height = 85/25.4)
# print(combined)
# dev.off()

# cat("✓ 发表级图表已保存\n")

# 4. Save statistical results
# results <- list(
# n_total = nrow(hrd_df),
# n_brca_mutant = sum(hrd_df$BRCA_status == "Mutant"),
# n_brca_wildtype = sum(hrd_df$BRCA_status == "Wildtype"),
# hrd_median_mutant = median(hrd_df$HRD[hrd_df$BRCA_status == "Mutant"]),
# hrd_median_wildtype = median(hrd_df$HRD[hrd_df$BRCA_status == "Wildtype"]),
# p_value = wt_test$p.value,
# n_hrd_high = sum(hrd_df$HRD >= 42)
# )

# saveRDS(results, "data/processed/final_analysis_results.rds")

# cat("\n=== 最终结果 ===\n")
# cat(sprintf("总样本: %d\n", results$n_total))
# cat(sprintf("BRCA突变: %d (HRD中位: %.1f)\n", results$n_brca_mutant, results$hrd_median_mutant))
# cat(sprintf("BRCA野生: %d (HRD中位: %.1f)\n", results$n_brca_wildtype, results$hrd_median_wildtype))
# cat(sprintf("统计显著性: p = %.4f\n", results$p_value))
# cat(sprintf("HRD ≥ 42: %d (%.1f%%)\n", results$n_hrd_high, 100*results$n_hrd_high/results$n_total))

# cat("\n✓ 所有分析完成\n")
