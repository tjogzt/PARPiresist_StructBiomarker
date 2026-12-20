#!/usr/bin/env R
# -------------------------------------------------------------------------
# Verify TCGA cancer type counts.
# Checks extracted project codes against the 33 standard TCGA codes.
# -------------------------------------------------------------------------

# cat("=== 验证TCGA癌种数量 ===\n\n")

# library(dplyr)

# Load Pan-Cancer mutation data
# brca_data <- readRDS("data/processed/pancancer_brca_mutations_annotated.rds")

# The 33 standard TCGA cancer type project codes
# tcga_projects <- c(
# "ACC", "BLCA", "BRCA", "CESC", "CHOL", "COAD", "DLBC", "GBM", "HNSC", 
# "KICH", "KIRC", "KIRP", "LAML", "LGG", "LIHC", "LUAD", "LUSC", "MESO",
# "OV", "PAAD", "PCPG", "PRAD", "READ", "SARC", "SKCM", "STAD", "TGCT",
# "THCA", "THYM", "UCEC", "UCS", "UVM", "LAML"
# )

# Check the extracted project codes
# cat("数据中发现的项目代码（前30个）：\n")
# project_codes <- unique(brca_data$project_code)
# cat(sprintf("总数：%d个\n", length(project_codes)))
# print(head(project_codes, 30))

# Count how many are in standard TCGA projects
# in_tcga <- project_codes[project_codes %in% tcga_projects]
# cat(sprintf("\n在TCGA 33个标准项目中的：%d个\n", length(in_tcga)))
# print(in_tcga)

# Non-standard codes
# not_tcga <- project_codes[!project_codes %in% tcga_projects]
# cat(sprintf("\n非TCGA标准项目代码：%d个\n", length(not_tcga)))
# print(head(not_tcga, 30))

# Check the sample ID format
# cat("\n样本ID示例（前10个）：\n")
# sample_ids <- unique(brca_data$sample)
# print(head(sample_ids, 10))

# TCGA sample ID format: TCGA-XX-XXXX-XX
# The correct project code should be in the 2nd segment
# cat("\n分析样本ID结构...\n")
# sample_structure <- sapply(head(sample_ids, 10), function(s) {
# parts <- strsplit(s, "-")[[1]]
# sprintf("Sample: %s | Parts: %s | Project code: %s", 
# s, paste(parts, collapse=" | "), parts[2])
# })
# cat(paste(sample_structure, collapse="\n"), "\n")

# Recount the standard TCGA cancer types
# brca_tcga_only <- brca_data %>%
# filter(project_code %in% tcga_projects)

# cat(sprintf("\n仅TCGA标准癌种：\n"))
# cat(sprintf("  突变记录：%d条\n", nrow(brca_tcga_only)))
# cat(sprintf("  癌种数：%d个\n", n_distinct(brca_tcga_only$project_code)))
# cat(sprintf("  样本数：%d个\n", n_distinct(brca_tcga_only$sample)))

# cat("\nTCGA标准癌种分布：\n")
# tcga_dist <- brca_tcga_only %>%
# group_by(project_code) %>%
# summarise(n = n(), .groups = "drop") %>%
# arrange(desc(n))
# print(tcga_dist)

