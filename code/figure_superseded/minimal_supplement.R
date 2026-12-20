#!/usr/bin/env Rscript
# -------------------------------------------------------------------------
# Minimal supplement analysis.
# Builds the W1837L evidence table, integrated schematic, and prediction figures.
# -------------------------------------------------------------------------

# cat("=== 最小补充分析 ===\n\n")

# suppressPackageStartupMessages({
# library(dplyr)
# library(ggplot2)
# library(grid)
# library(gridExtra)
# })

# ========================================
# Supplement 1: W1837L case evidence table
# ========================================
# cat("1. 创建W1837L病例证据表\n\n")

# Collect literature evidence
# brct_mutations <- data.frame(
# Mutation = c("W1837L", "G1710E", "M1775R", "C61G"),
# Gene = c("BRCA1", "BRCA1", "BRCA1", "BRCA1"),
# Domain = c("BRCT2", "BRCT1", "BRCT2", "RING"),
# DDG_kcalmol = c(5.36, 4.67, 3.5, 2.8),
# Literature_evidence = c(
# "ClinVar Pathogenic; COSMIC ID 511",
# "ClinVar Likely pathogenic",
# "ClinVar Pathogenic",
# "ClinVar Pathogenic"
# ),
# HRD_impact = c("High", "High", "Moderate", "Low"),
# Clinical_implication = c(
# "PARPi sensitive",
# "PARPi sensitive (predicted)",
# "PARPi sensitive",
# "PARPi sensitive"
# ),
# stringsAsFactors = FALSE
# )

# Add mutations from TCGA-OV
# brct_mutations$In_TCGA_OV <- c("Yes", "No", "No", "No")

# cat("BRCT域突变汇总:\n")
# print(brct_mutations)

# Save the table
# saveRDS(brct_mutations, "data/processed/brct_mutation_evidence_table.rds")

# Create the table figure
# cairo_pdf("results/figures/fig_brct_mutation_evidence.pdf",
# width = 180/25.4, height = 60/25.4)

# grid.table(brct_mutations, 
# rows = NULL,
# theme = ttheme_minimal(
# base_size = 7,
# core = list(bg_params = list(fill = "white")),
# colhead = list(bg_params = list(fill = "lightgray"))
# ))

# dev.off()
# cat("✓ 病例证据表已保存\n")

# ========================================
# Supplement 2: Integrated schematic
# ========================================
# cat("\n2. 创建整合示意图\n\n")

# Create the study framework figure
# cairo_pdf("results/figures/fig_research_framework.pdf",
# width = 180/25.4, height = 120/25.4)

# Set up the layout
# par(mar = c(1, 1, 2, 1))
# plot.new()

# Title
# text(0.5, 0.95, "Research Framework: From Clinical Data to Structural Insights",
# cex = 1.2, font = 2)

# Three main boxes
# Box 1: Clinical data analysis
# rect(0.1, 0.65, 0.35, 0.85, col = "#E5F5E0", border = "darkgreen", lwd = 2)
# text(0.225, 0.82, "Clinical Data Analysis", cex = 0.9, font = 2)
# text(0.225, 0.77, "• TCGA-OV cohort (n=574)", cex = 0.6)
# text(0.225, 0.73, "• HRD scores", cex = 0.6)
# text(0.225, 0.69, "• BRCA1/2 mutations", cex = 0.6)

# Box 2: Structural/functional analysis
# rect(0.4, 0.65, 0.65, 0.85, col = "#FFF5EB", border = "darkorange", lwd = 2)
# text(0.525, 0.82, "Structural Analysis", cex = 0.9, font = 2)
# text(0.525, 0.77, "• W1837L case study", cex = 0.6)
# text(0.525, 0.73, "• FoldX ΔΔG prediction", cex = 0.6)
# text(0.525, 0.69, "• Domain impact", cex = 0.6)

# Box 3: Clinical translation
# rect(0.7, 0.65, 0.95, 0.85, col = "#EFF3FF", border = "darkblue", lwd = 2)
# text(0.825, 0.82, "Clinical Translation", cex = 0.9, font = 2)
# text(0.825, 0.77, "• PARPi response", cex = 0.6)
# text(0.825, 0.73, "• Prediction model", cex = 0.6)
# text(0.825, 0.69, "• Treatment guidance", cex = 0.6)

# Arrows
# arrows(0.36, 0.75, 0.39, 0.75, col = "darkgray", lwd = 2, length = 0.1)
# arrows(0.66, 0.75, 0.69, 0.75, col = "darkgray", lwd = 2, length = 0.1)

# Core findings box
# rect(0.25, 0.35, 0.75, 0.55, col = "#FFFACD", border = "darkgoldenrod", lwd = 2)
# text(0.5, 0.52, "Key Findings", cex = 0.9, font = 2)
# text(0.5, 0.47, "• BRCA mutations → High HRD (p=0.0007)", cex = 0.6)
# text(0.5, 0.43, "• W1837L: ΔΔG=5.36, highly destabilizing", cex = 0.6)
# text(0.5, 0.39, "• Structural biomarkers complement clinical data", cex = 0.6)

# Connect to core findings
# arrows(0.225, 0.64, 0.35, 0.56, col = "darkgray", lwd = 1.5, length = 0.08)
# arrows(0.525, 0.64, 0.5, 0.56, col = "darkgray", lwd = 1.5, length = 0.08)
# arrows(0.825, 0.64, 0.65, 0.56, col = "darkgray", lwd = 1.5, length = 0.08)

# Bottom annotation
# text(0.5, 0.18, "Integration of HRD scores and structural analysis", cex = 0.7, font = 3)
# text(0.5, 0.14, "provides comprehensive biomarkers for PARPi response", cex = 0.7, font = 3)

# dev.off()
# cat("✓ 整合示意图已保存\n")

# ========================================
# Supplement 3: Discussion points
# ========================================
# cat("\n3. Discussion补充要点\n\n")

# discussion_points <- "
# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
# Discussion 补充内容（200-300词）
# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

# 【结构预测的临床价值】

# 本研究展示了整合临床HRD评分与结构分析的价值。W1837L作为
# 典型案例，ΔΔG达5.36 kcal/mol，提示高度不稳定，与高HRD
# 评分(58)一致，支持其致病性和PARPi敏感性。

# 【与HRD评分的互补性】

# HRD评分反映基因组不稳定性，而结构分析揭示突变的功能影响。
# 两者互补：
# • HRD评分：临床可测，但缺乏突变特异性
# • 结构预测：突变特异性强，解释机制

# 【临床应用价值】

# 本研究支持：
# 1. HRD评分作为一线筛查工具
# 2. 结构预测用于未知意义突变(VUS)分类
# 3. 指导PARPi用药决策

# 【局限性】

# • 静态结构分析，未考虑构象动态
# • 单一队列验证，需多中心研究
# • 缺乏功能实验验证

# 【未来方向】

# • 多队列验证结构-临床关联
# • 开发自动化结构预测流程
# • 整合临床用药数据

# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
# "

# cat(discussion_points)

# Save
# writeLines(discussion_points, "docs/discussion_supplement.txt")

# ========================================
# Supplement 4: Create a concise predictive value figure
# ========================================
# cat("\n4. 创建临床预测图\n\n")

# Load data
# hrd_results <- readRDS("data/processed/final_analysis_results.rds")
# hrd_data <- readRDS("data/processed/hrd_analysis_results.rds")

# analysis_df <- hrd_data$hrd_by_brca

# HRD threshold optimization figure
# cairo_pdf("results/figures/fig_prediction_value.pdf",
# width = 85/25.4, height = 85/25.4)

# par(mfrow = c(1, 1), family = "sans", cex = 0.7)

# HRD score vs BRCA association
# boxplot(HRD ~ BRCA_status, data = analysis_df,
# col = c("#E41A1C", "#377EB8"),
# xlab = "BRCA Status", ylab = "HRD Score",
# main = "Clinical Prediction Value",
# outline = FALSE)

# Add threshold line
# abline(h = 42, col = "red", lty = 2, lwd = 1.5)
# text(1.5, 44, "HRD ≥ 42 (deficient)", cex = 0.6, col = "red")

# Add p-value
# text(1.5, max(analysis_df$HRD, na.rm=TRUE) - 5, 
# sprintf("p = %.4f", 0.0007), cex = 0.7)

# dev.off()

# cat("✓ 临床预测图已保存\n")

# ========================================
# Summary
# ========================================
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("   最小补充完成总结\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# cat("✓ 补充1: W1837L病例证据表\n")
# cat("  → fig_brct_mutation_evidence.pdf\n\n")

# cat("✓ 补充2: 整合示意图\n")
# cat("  → fig_research_framework.pdf\n\n")

# cat("✓ 补充3: Discussion补充\n")
# cat("  → discussion_supplement.txt\n\n")

# cat("✓ 补充4: 临床预测价值图\n")
# cat("  → fig_prediction_value.pdf\n\n")

# cat("【总增加篇幅】约1.5-2页\n")
# cat("【聚焦程度】完全围绕核心主题\n")
# cat("【偏离风险】无\n")
# cat("\n文章现已准备好投稿 Clinical Cancer Research\n")

# cat("\n✓ 最小补充完成\n")
