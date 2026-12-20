#!/usr/bin/env R
# -------------------------------------------------------------------------
# Generate deep-analysis visualization figures.
# Plots mutation/DDG heatmaps, PPI impact, pathogenicity, and domain-specific panels.
# -------------------------------------------------------------------------

# cat("=== 生成深度分析可视化图表 ===\n\n")

# suppressPackageStartupMessages({
# library(ggplot2)
# library(dplyr)
# library(pheatmap)
# library(gridExtra)
# library(scales)
# })

# Load analysis results
# mutations <- readRDS("data/processed/mutations_deep_analysis.rds")
# cat(sprintf("加载%d个突变\n\n", nrow(mutations)))

# Create the output directory
# dir.create("results/figures/deep_analysis", showWarnings = FALSE, recursive = TRUE)

# Global theme
# theme_set(theme_bw(base_size = 7))

# ============================================
# Figure 1: Mutation distribution and ΔΔG heatmap
# ============================================
# cat("生成Figure 1：突变分布热图...\n")

# cairo_pdf("results/figures/deep_analysis/fig1_mutation_distribution.pdf", 
# width = 180/25.4, height = 85/25.4)
# par(mar = c(4, 4, 2, 1), family = "Helvetica", ps = 7)

# Color by position and domain
# plot_data <- mutations %>%
# filter(!is.na(position)) %>%
# arrange(gene, position)

# BRCA1
# brca1_data <- plot_data %>% filter(gene == "BRCA1")
# plot(brca1_data$position, brca1_data$ddg_predicted,
# pch = 19, col = alpha("red", 0.6),
# xlab = "BRCA1 Position", ylab = "Predicted ΔΔG (kcal/mol)",
# main = "BRCA1 Mutations", cex = 0.8)
# abline(h = 3, lty = 2, col = "blue", lwd = 0.5)
# text(500, 3.2, "High Impact Threshold", cex = 0.6, col = "blue")

# Annotate key domains
# rect(1, 0, 100, 0.5, col = alpha("yellow", 0.3), border = NA)
# text(50, 0.25, "RING", cex = 0.5)
# rect(1646, 0, 1855, 0.5, col = alpha("green", 0.3), border = NA)
# text(1750, 0.25, "BRCT", cex = 0.5)

# dev.off()

# ============================================
# Figure 2: PPI impact score distribution
# ============================================
# cat("生成Figure 2：PPI影响分布...\n")

# cairo_pdf("results/figures/deep_analysis/fig2_ppi_impact.pdf",
# width = 85/25.4, height = 85/25.4, family = "Helvetica")

# ppi_plot <- mutations %>%
# ggplot(aes(x = ppi_impact, fill = gene)) +
# geom_bar(position = "dodge", width = 0.7) +
# scale_fill_manual(values = c("BRCA1" = "#E41A1C", "BRCA2" = "#377EB8")) +
# labs(x = "PPI Impact Level", y = "Number of Mutations",
# title = "Protein-Protein Interaction Impact") +
# theme(axis.text.x = element_text(angle = 45, hjust = 1))

# print(ppi_plot)
# dev.off()

# ============================================
# Figure 3: Pathogenicity score distribution
# ============================================
# cat("生成Figure 3：致病性评分分布...\n")

# cairo_pdf("results/figures/deep_analysis/fig3_pathogenicity.pdf",
# width = 120/25.4, height = 85/25.4, family = "Helvetica")

# Distribution plot
# p1 <- mutations %>%
# ggplot(aes(x = pathogenicity_score, fill = gene)) +
# geom_density(alpha = 0.5) +
# scale_fill_manual(values = c("BRCA1" = "#E41A1C", "BRCA2" = "#377EB8")) +
# labs(x = "Pathogenicity Score", y = "Density") +
# geom_vline(xintercept = c(2, 3, 4), lty = 2, color = "gray50", size = 0.3) +
# annotate("text", x = c(1.5, 2.5, 3.5, 4.5), y = 0.5, 
# label = c("Benign", "Uncertain", "Del", "Path"), 
# size = 1.5, color = "gray30")

# Classification statistics
# p2 <- mutations %>%
# ggplot(aes(x = pathogenicity_class, fill = gene)) +
# geom_bar(position = "dodge", width = 0.7) +
# scale_fill_manual(values = c("BRCA1" = "#E41A1C", "BRCA2" = "#377EB8")) +
# labs(x = "", y = "Count") +
# theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 5))

# grid.arrange(p1, p2, ncol = 2, widths = c(1.2, 1))
# dev.off()

# ============================================
# Figure 4: Domain-specific analysis
# ============================================
# cat("生成Figure 4：结构域分析...\n")

# cairo_pdf("results/figures/deep_analysis/fig4_domain_analysis.pdf",
# width = 120/25.4, height = 85/25.4, family = "Helvetica")

# domain_summary <- mutations %>%
# group_by(gene, domain) %>%
# summarise(
# n = n(),
# mean_ddg = mean(ddg_predicted),
# mean_pathogenicity = mean(pathogenicity_score),
# .groups = "drop"
# )

# p3 <- domain_summary %>%
# ggplot(aes(x = domain, y = mean_pathogenicity, fill = gene)) +
# geom_bar(stat = "identity", position = "dodge", width = 0.7) +
# scale_fill_manual(values = c("BRCA1" = "#E41A1C", "BRCA2" = "#377EB8")) +
# labs(x = "", y = "Mean Pathogenicity Score") +
# coord_flip() +
# theme(axis.text.y = element_text(size = 6))

# p4 <- domain_summary %>%
# ggplot(aes(x = domain, y = mean_ddg, fill = gene)) +
# geom_bar(stat = "identity", position = "dodge", width = 0.7) +
# scale_fill_manual(values = c("BRCA1" = "#E41A1C", "BRCA2" = "#377EB8")) +
# labs(x = "", y = "Mean ΔΔG (kcal/mol)") +
# coord_flip() +
# theme(axis.text.y = element_text(size = 6))

# grid.arrange(p3, p4, ncol = 2)
# dev.off()

# ============================================
# Figure 5: Top mutation features
# ============================================
# cat("生成Figure 5：Top突变...\n")

# cairo_pdf("results/figures/deep_analysis/fig5_top_mutations.pdf",
# width = 180/25.4, height = 60/25.4, family = "Helvetica")

# top_mutations <- mutations %>%
# arrange(desc(pathogenicity_score)) %>%
# head(20) %>%
# mutate(label = paste(gene, mutation, sep = ": "))

# top_mutations %>%
# mutate(label = factor(label, levels = rev(label))) %>%
# ggplot(aes(x = label, y = pathogenicity_score, fill = domain)) +
# geom_bar(stat = "identity", width = 0.8) +
# scale_fill_brewer(palette = "Set2") +
# labs(x = "", y = "Pathogenicity Score") +
# coord_flip() +
# theme(axis.text.y = element_text(size = 5)) +
# geom_hline(yintercept = 4, lty = 2, color = "red", size = 0.3)

# dev.off()

# ============================================
# Summary Statistics
# ============================================
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  深度分析可视化完成！\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# cat("生成图表：\n")
# cat("  1. fig1_mutation_distribution.pdf - 突变ΔΔG分布\n")
# cat("  2. fig2_ppi_impact.pdf - PPI影响分布\n")
# cat("  3. fig3_pathogenicity.pdf - 致病性评分\n")
# cat("  4. fig4_domain_analysis.pdf - 结构域分析\n")
# cat("  5. fig5_top_mutations.pdf - Top 20突变\n\n")

# cat("关键统计：\n")
# cat(sprintf("  高稳定性影响：%d个 (%.1f%%)\n", 
# sum(mutations$stability_impact == "High"),
# 100*mean(mutations$stability_impact == "High")))
# cat(sprintf("  关键PPI影响：%d个 (%.1f%%)\n",
# sum(mutations$ppi_impact %in% c("Critical", "High")),
# 100*mean(mutations$ppi_impact %in% c("Critical", "High"))))
# cat(sprintf("  可能致病：%d个 (%.1f%%)\n",
# sum(mutations$pathogenicity_class == "Likely Pathogenic"),
# 100*mean(mutations$pathogenicity_class == "Likely Pathogenic")))

# Save the statistics summary
# summary_df <- data.frame(
# Category = c("Total Mutations", "High Stability Impact", "Critical PPI Impact", 
# "Likely Pathogenic"),
# Count = c(nrow(mutations),
# sum(mutations$stability_impact == "High"),
# sum(mutations$ppi_impact %in% c("Critical", "High")),
# sum(mutations$pathogenicity_class == "Likely Pathogenic")),
# Percentage = c(100,
# 100*mean(mutations$stability_impact == "High"),
# 100*mean(mutations$ppi_impact %in% c("Critical", "High")),
# 100*mean(mutations$pathogenicity_class == "Likely Pathogenic"))
# )

# write.csv(summary_df, "data/processed/visualization_summary.csv", row.names = FALSE)

# cat("\n✓ 所有图表已生成！\n")
