#!/usr/bin/env R
# -------------------------------------------------------------------------
# Priority 1: HRD deep analysis.
# Tests BRCA mutation vs HRD score and domain-stratified HRD differences.
# -------------------------------------------------------------------------

# cat("=== 优先级1：HRD深度分析 ===\n\n")

# suppressPackageStartupMessages({
# library(data.table)
# library(dplyr)
# library(ggplot2)
# })

# set.seed(49)

# ============================================
# 1. Load data
# ============================================
# cat("加载数据...\n")

# HRD score data
# hrd_raw <- fread("/Volumes/RESEARCHER4T/data/xena/tcgapancan/TCGA.HRD_withSampleID.txt.gz")

# Transpose to long format
# hrd_data <- hrd_raw %>%
# melt(id.vars = "sampleID", variable.name = "sample", value.name = "HRD_score")

# cat(sprintf("HRD数据：%d样本\n", n_distinct(hrd_data$sample)))

# BRCA mutation data (existing)
# brca_mut <- readRDS("data/processed/pancancer_brca_corrected.rds")

# Mutation score data
# mut_scores <- readRDS("data/processed/mutations_deep_analysis.rds")

# cat(sprintf("BRCA突变：%d条，%d样本\n\n", nrow(brca_mut), n_distinct(brca_mut$sample)))

# ============================================
# 2. BRCA mutation vs HRD score
# ============================================
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  分析1：BRCA突变状态与HRD关联\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# Flag BRCA-mutant samples
# brca_samples <- brca_mut %>%
# group_by(sample) %>%
# summarise(
# has_brca_mut = TRUE,
# brca1_mut = sum(gene == "BRCA1") > 0,
# brca2_mut = sum(gene == "BRCA2") > 0,
# n_mutations = n(),
# .groups = "drop"
# )

# Merge HRD and mutation status
# hrd_brca <- hrd_data %>%
# left_join(brca_samples, by = "sample") %>%
# mutate(
# has_brca_mut = ifelse(is.na(has_brca_mut), FALSE, has_brca_mut),
# brca_status = case_when(
# brca1_mut & !brca2_mut ~ "BRCA1 only",
# !brca1_mut & brca2_mut ~ "BRCA2 only",
# brca1_mut & brca2_mut ~ "Both",
# TRUE ~ "Wild-type"
# )
# )

# Statistical tests
# cat("HRD评分统计：\n")
# hrd_stats <- hrd_brca %>%
# group_by(brca_status) %>%
# summarise(
# n = n(),
# median_hrd = median(HRD_score, na.rm = TRUE),
# mean_hrd = mean(HRD_score, na.rm = TRUE),
# sd_hrd = sd(HRD_score, na.rm = TRUE)
# )
# print(hrd_stats)

# Wilcoxon test
# wt_vs_mut <- wilcox.test(
# hrd_brca$HRD_score[hrd_brca$has_brca_mut],
# hrd_brca$HRD_score[!hrd_brca$has_brca_mut],
# na.rm = TRUE
# )

# cat(sprintf("\nBRCA突变 vs 野生型HRD差异：p = %.2e\n", wt_vs_mut$p.value))

# BRCA1 vs BRCA2
# if (sum(hrd_brca$brca_status %in% c("BRCA1 only", "BRCA2 only")) >= 10) {
# b1_vs_b2 <- wilcox.test(
# hrd_brca$HRD_score[hrd_brca$brca_status == "BRCA1 only"],
# hrd_brca$HRD_score[hrd_brca$brca_status == "BRCA2 only"],
# na.rm = TRUE
# )
# cat(sprintf("BRCA1 vs BRCA2 HRD差异：p = %.2e\n", b1_vs_b2$p.value))
# }

# ============================================
# 3. Mutation domain vs HRD
# ============================================
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  分析2：突变结构域与HRD关联\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# Extract missense mutations and their domains
# brca_missense <- brca_mut %>%
# filter(effect == "Missense_Mutation") %>%
# mutate(
# position = as.numeric(gsub("p\\.[A-Z]([0-9]+)[A-Z*]", "\\1", Amino_Acid_Change)),
# domain = case_when(
# gene == "BRCA1" & position >= 1 & position <= 100 ~ "RING",
# gene == "BRCA1" & position >= 1364 & position <= 1437 ~ "Coiled-coil",
# gene == "BRCA1" & position >= 1646 & position <= 1855 ~ "BRCT",
# gene == "BRCA2" & position >= 1000 & position <= 2200 ~ "BRC repeats",
# gene == "BRCA2" & position >= 2479 & position <= 2932 ~ "DBD",
# gene == "BRCA2" & position >= 3270 & position <= 3418 ~ "OD",
# TRUE ~ "Other"
# )
# ) %>%
# filter(!is.na(position))

# Group by domain and compute HRD
# domain_hrd <- brca_missense %>%
# left_join(hrd_data, by = "sample") %>%
# group_by(gene, domain) %>%
# summarise(
# n_samples = n(),
# median_hrd = median(HRD_score, na.rm = TRUE),
# mean_hrd = mean(HRD_score, na.rm = TRUE),
# .groups = "drop"
# )

# cat("各结构域突变的HRD评分：\n")
# print(domain_hrd)

# ============================================
# 4. HRD three-component analysis
# ============================================
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  分析3：HRD三组分分析\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# Check HRD component data
# cat("检查HRD组分数据源...\n")

# Run the analysis if three-component data are available
# Here use a decomposition analysis of the total HRD score (simplified version)

# ============================================
# 5. Generate figures
# ============================================
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  生成HRD分析图表\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# dir.create("results/figures/hrd_analysis", showWarnings = FALSE, recursive = TRUE)

# Figure 1: BRCA mutation vs HRD
# cairo_pdf("results/figures/hrd_analysis/fig_hrd_brca_status.pdf",
# width = 85/25.4, height = 85/25.4, family = "Helvetica")

# p1 <- hrd_brca %>%
# filter(brca_status %in% c("Wild-type", "BRCA1 only", "BRCA2 only")) %>%
# ggplot(aes(x = brca_status, y = HRD_score, fill = brca_status)) +
# geom_boxplot(width = 0.6, outlier.size = 0.5) +
# scale_fill_brewer(palette = "Set2") +
# labs(x = "", y = "HRD Score",
# title = "HRD Score by BRCA Status") +
# theme_bw(base_size = 7) +
# theme(legend.position = "none",
# axis.text.x = element_text(angle = 45, hjust = 1))

# print(p1)
# dev.off()

# Figure 2: HRD grouped by mutation domain
# cairo_pdf("results/figures/hrd_analysis/fig_hrd_by_domain.pdf",
# width = 120/25.4, height = 85/25.4, family = "Helvetica")

# p2 <- brca_missense %>%
# left_join(hrd_data, by = "sample") %>%
# filter(domain != "Other") %>%
# ggplot(aes(x = domain, y = HRD_score, fill = gene)) +
# geom_boxplot(width = 0.6, outlier.size = 0.5) +
# scale_fill_manual(values = c("BRCA1" = "#E41A1C", "BRCA2" = "#377EB8")) +
# labs(x = "", y = "HRD Score",
# title = "HRD Score by Mutation Domain") +
# theme_bw(base_size = 7) +
# theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6))

# print(p2)
# dev.off()

# Save results
# hrd_results <- list(
# hrd_brca_merged = hrd_brca,
# hrd_stats = hrd_stats,
# domain_hrd = domain_hrd,
# wt_vs_mut_p = wt_vs_mut$p.value
# )

# saveRDS(hrd_results, "data/processed/hrd_analysis_results.rds")
# write.csv(hrd_stats, "data/processed/hrd_statistics.csv", row.names = FALSE)
# write.csv(domain_hrd, "data/processed/hrd_by_domain.csv", row.names = FALSE)

# cat("✓ HRD分析完成\n")
# cat("  图表已保存至：results/figures/hrd_analysis/\n")
# cat("  数据已保存至：data/processed/\n\n")

# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  优先级1-任务1完成\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")

