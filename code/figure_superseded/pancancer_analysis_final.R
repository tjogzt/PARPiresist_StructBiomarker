#!/usr/bin/env R
# -------------------------------------------------------------------------
# Pan-cancer BRCA mutation complete analysis.
# Parses TCGA project codes, maps domains, and summarizes missense mutations.
# -------------------------------------------------------------------------

# cat("=== Pan-Cancer BRCA突变完整分析 ===\n\n")

# suppressPackageStartupMessages({
# library(data.table)
# library(dplyr)
# })

# Load the extracted mutation data
# brca_all <- readRDS("data/processed/pancancer_brca_all_mutations.rds")
# hrd_data <- readRDS("data/processed/pancancer_hrd_scores.rds")

# cat(sprintf("BRCA突变总数：%d条\n", nrow(brca_all)))

# Correctly parse cancer type
# TCGA sample ID format: TCGA-XX-XXXX-XX
# The cancer type code is in the sample barcode

# Define the cancer type code mapping (TCGA project codes)
# cancer_codes <- data.frame(
# code = c("OV", "BRCA", "UCEC", "PRAD", "PAAD", "LUAD", "LUSC", "COAD", 
# "READ", "GBM", "KIRC", "KIRP", "LIHC", "STAD", "BLCA", "HNSC"),
# name = c("Ovarian serous cystadenocarcinoma", "Breast invasive carcinoma",
# "Uterine Corpus Endometrial Carcinoma", "Prostate adenocarcinoma",
# "Pancreatic adenocarcinoma", "Lung adenocarcinoma", 
# "Lung squamous cell carcinoma", "Colon adenocarcinoma",
# "Rectum adenocarcinoma", "Glioblastoma multiforme",
# "Kidney renal clear cell carcinoma", 
# "Kidney renal papillary cell carcinoma",
# "Liver hepatocellular carcinoma", "Stomach adenocarcinoma",
# "Bladder Urothelial Carcinoma", 
# "Head and Neck squamous cell carcinoma")
# )

# Extract the project code from the sample ID
# brca_all <- brca_all %>%
# mutate(
    # Extract the project code (2nd segment)
# project_code = sapply(strsplit(sample, "-"), function(x) x[2]),
# cancer_name = case_when(
# project_code == "OV" ~ "Ovarian Cancer",
# project_code == "BRCA" ~ "Breast Cancer",
# project_code == "UCEC" ~ "Endometrial Cancer",
# project_code == "PRAD" ~ "Prostate Cancer",
# project_code == "PAAD" ~ "Pancreatic Cancer",
# project_code == "LUAD" ~ "Lung Adenocarcinoma",
# project_code == "LUSC" ~ "Lung Squamous Cell Carcinoma",
# project_code == "COAD" ~ "Colon Cancer",
# project_code == "GBM" ~ "Glioblastoma",
# project_code == "KIRC" ~ "Kidney Clear Cell",
# project_code == "LIHC" ~ "Liver Cancer",
# project_code == "STAD" ~ "Stomach Cancer",
# project_code == "BLCA" ~ "Bladder Cancer",
# project_code == "HNSC" ~ "Head and Neck Cancer",
# TRUE ~ paste("Other:", project_code)
# )
# )

# Count per cancer type
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  各癌种BRCA突变分布\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# cancer_distribution <- brca_all %>%
# group_by(project_code, cancer_name, gene) %>%
# summarise(
# n_mutations = n(),
# n_samples = n_distinct(sample),
# .groups = "drop"
# ) %>%
# arrange(desc(n_mutations))

# print(cancer_distribution)

# Missense mutation analysis
# brca_missense <- brca_all %>%
# filter(effect == "Missense_Mutation") %>%
# mutate(
# position = as.numeric(gsub("p\\.[A-Z]([0-9]+)[A-Z*]", "\\1", Amino_Acid_Change)),
# wt_aa = gsub("p\\.([A-Z])[0-9]+[A-Z*]", "\\1", Amino_Acid_Change),
# mut_aa = gsub("p\\.[A-Z][0-9]+([A-Z*])", "\\1", Amino_Acid_Change)
# ) %>%
# filter(!is.na(position))

# Unique mutations
# unique_mutations <- brca_missense %>%
# group_by(gene, Amino_Acid_Change, position, wt_aa, mut_aa) %>%
# summarise(
# frequency = n(),
# n_cancers = n_distinct(project_code),
# cancer_types = paste(unique(project_code), collapse = ", "),
# .groups = "drop"
# ) %>%
# arrange(desc(frequency))

# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  高频错义突变（≥2次）\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# high_freq_mutations <- unique_mutations %>%
# filter(frequency >= 2) %>%
# mutate(mutation_label = paste(gene, Amino_Acid_Change, sep = ": "))

# print(high_freq_mutations)

# Domain mapping
# brca_missense <- brca_missense %>%
# mutate(
# domain = case_when(
# gene == "BRCA1" & position >= 1 & position <= 100 ~ "RING",
# gene == "BRCA1" & position >= 1364 & position <= 1437 ~ "Coiled-coil",
# gene == "BRCA1" & position >= 1646 & position <= 1736 ~ "BRCT1",
# gene == "BRCA1" & position >= 1760 & position <= 1855 ~ "BRCT2",
# gene == "BRCA2" & position >= 1000 & position <= 2000 ~ "BRC repeats",
# gene == "BRCA2" & position >= 2479 & position <= 2932 ~ "DBD",
# gene == "BRCA2" & position >= 3270 & position <= 3418 ~ "OD",
# TRUE ~ "Other"
# )
# )

# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  突变结构域分布\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# domain_distribution <- brca_missense %>%
# group_by(gene, domain) %>%
# summarise(count = n(), .groups = "drop") %>%
# arrange(gene, desc(count))

# print(domain_distribution)

# Save results
# saveRDS(brca_all, "data/processed/pancancer_brca_mutations_annotated.rds")
# saveRDS(brca_missense, "data/processed/pancancer_brca_missense_annotated.rds")
# saveRDS(unique_mutations, "data/processed/pancancer_unique_mutations.rds")
# write.csv(cancer_distribution, "data/processed/pancancer_cancer_type_distribution.csv", row.names = FALSE)

# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  Pan-Cancer分析完成！\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# cat("关键成果：\n")
# cat(sprintf("  总BRCA突变：%d条\n", nrow(brca_all)))
# cat(sprintf("  错义突变：%d条\n", nrow(brca_missense)))
# cat(sprintf("  唯一错义突变：%d个\n", nrow(unique_mutations)))
# cat(sprintf("  涉及癌种数：%d个\n", n_distinct(brca_all$project_code)))
# cat(sprintf("  高频突变（≥2次）：%d个\n", sum(unique_mutations$frequency >= 2)))

