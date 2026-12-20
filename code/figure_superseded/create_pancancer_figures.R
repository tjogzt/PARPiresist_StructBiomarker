#!/usr/bin/env R
# -------------------------------------------------------------------------
# Generate pan-cancer analysis figures.
# Plots mutation distribution, domain distribution, and summary statistics.
# -------------------------------------------------------------------------

# cat("=== 生成Pan-Cancer分析图表 ===\n\n")

# suppressPackageStartupMessages({
# library(ggplot2)
# library(dplyr)
# library(data.table)
# })

# Load data
# brca_missense <- readRDS("data/processed/pancancer_brca_missense_annotated.rds")
# cancer_dist <- read.csv("data/processed/pancancer_cancer_type_distribution.csv")
# unique_muts <- readRDS("data/processed/pancancer_unique_mutations.rds")

# dir.create("results/figures/pancancer", showWarnings = FALSE, recursive = TRUE)

# theme_set(theme_bw(base_size = 7))

# Figure 1: Mutation distribution
# cat("生成Figure 1：突变位置分布...\n")

# cairo_pdf("results/figures/pancancer/fig_pancancer_mutations.pdf",
# width = 180/25.4, height = 120/25.4)

# p1 <- brca_missense %>%
# filter(!is.na(position)) %>%
# ggplot(aes(x = position, fill = gene)) +
# geom_histogram(binwidth = 50, position = "identity", alpha = 0.7) +
# scale_fill_manual(values = c("BRCA1" = "#E41A1C", "BRCA2" = "#377EB8")) +
# labs(x = "Protein Position", y = "Number of Mutations",
# title = "Pan-Cancer BRCA Mutation Distribution",
# subtitle = sprintf("Total: %d missense mutations from %d cancer types", 
# nrow(brca_missense), n_distinct(brca_missense$project_code))) +
# facet_wrap(~gene, scales = "free_x", nrow = 2) +
# theme(strip.text = element_text(size = 8, face = "bold"))

# print(p1)
# dev.off()

# Figure 2: Domain distribution
# cat("生成Figure 2：结构域分布...\n")

# cairo_pdf("results/figures/pancancer/fig_domain_distribution.pdf",
# width = 85/25.4, height = 85/25.4)

# p2 <- brca_missense %>%
# group_by(gene, domain) %>%
# summarise(count = n(), .groups = "drop") %>%
# ggplot(aes(x = domain, y = count, fill = gene)) +
# geom_bar(stat = "identity", position = "dodge", width = 0.7) +
# scale_fill_manual(values = c("BRCA1" = "#E41A1C", "BRCA2" = "#377EB8")) +
# labs(x = "", y = "Number of Mutations",
# title = "Mutations by Domain") +
# coord_flip() +
# theme(axis.text.y = element_text(size = 6))

# print(p2)
# dev.off()

# Figure 3: Summary statistics figure
# cat("生成Figure 3：泛癌vs TCGA-OV比较...\n")

# cairo_pdf("results/figures/pancancer/fig_comparison.pdf",
# width = 120/25.4, height = 60/25.4)

# comparison_data <- data.frame(
# Dataset = c("TCGA-OV", "Pan-Cancer"),
# Missense_Mutations = c(4, nrow(unique_muts)),
# Cancer_Types = c(1, n_distinct(brca_missense$project_code)),
# Samples = c(407, n_distinct(brca_missense$sample))
# )

# p3 <- comparison_data %>%
# mutate(Dataset = factor(Dataset, levels = c("TCGA-OV", "Pan-Cancer"))) %>%
# ggplot(aes(x = Dataset, y = Missense_Mutations, fill = Dataset)) +
# geom_bar(stat = "identity", width = 0.6) +
# scale_fill_manual(values = c("TCGA-OV" = "#4DAF4A", "Pan-Cancer" = "#984EA3")) +
# labs(x = "", y = "Unique Missense Mutations",
# title = "Data Expansion: TCGA-OV vs Pan-Cancer") +
# geom_text(aes(label = Missense_Mutations), vjust = -0.5, size = 3) +
# theme(legend.position = "none")

# print(p3)
# dev.off()

# Generate the statistics summary
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  Pan-Cancer分析统计摘要\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# summary_stats <- data.frame(
# Metric = c("Total BRCA Mutations", "Missense Mutations", 
# "Unique Missense Mutations", "Cancer Types",
# "Samples Affected", "High-frequency Mutations (≥2)"),
# Value = c(nrow(readRDS("data/processed/pancancer_brca_all_mutations.rds")),
# nrow(brca_missense),
# nrow(unique_muts),
# n_distinct(brca_missense$project_code),
# n_distinct(brca_missense$sample),
# sum(unique_muts$frequency >= 2))
# )

# print(summary_stats)

# write.csv(summary_stats, "data/processed/pancancer_summary_stats.csv", row.names = FALSE)

# cat("\n✓ Pan-Cancer图表已生成\n")
# cat("  保存位置：results/figures/pancancer/\n")

