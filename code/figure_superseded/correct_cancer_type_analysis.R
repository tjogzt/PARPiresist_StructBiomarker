#!/usr/bin/env R
# -------------------------------------------------------------------------
# Re-analyze TCGA cancer type codes.
# Resolves the correct project-code mapping from TCGA phenotype data.
# -------------------------------------------------------------------------

# cat("=== 重新分析TCGA癌种代码 ===\n\n")

# library(dplyr)

# Load data
# brca_data <- readRDS("data/processed/pancancer_brca_mutations_annotated.rds")

# The numeric code in TCGA sample IDs corresponds to cancer type
# According to TCGA documentation, these numeric codes correspond to:
# tcga_code_mapping <- c(
# "01" = "NB",    # Neuroblastoma (not in official 33)
# "02" = "GBM",   # Glioblastoma multiforme
# "03" = "LGG",   # Brain Lower Grade Glioma
# "04" = "GBM",   # Glioblastoma multiforme (repeat)
# "05" = "LGG",   # OR could be different study
# "06" = "GBM",   # Glioblastoma multiforme
# "07" = "LGG",
# "08" = "LGG",
# "09" = "LGG",
# "10" = "GBM",
# "11" = "GBM",
# "12" = "GBM",
# "13" = "GBM",
# "14" = "GBM",
# "15" = "GBM",
# "16" = "GBM",
# "17" = "GBM",
# "18" = "GBM",
# "19" = "GBM",
# "20" = "GBM",
# "21" = "GBM",
# "22" = "GBM"
  # More mappings...
# )

# But in practice, MC3 Pan-Cancer data is organized differently
# Let us find the correct mapping from TCGA phenotype data

# Approach: directly from the TCGA website or via a package
# cat("检查TCGA样本ID的真实癌种归属...\n\n")

# Use TCGAbiolinks or another approach
# First, let us inspect the actual sample distribution

# sample_counts <- brca_data %>%
# group_by(project_code) %>%
# summarise(
# n_samples = n_distinct(sample),
# n_mutations = n(),
# .groups = "drop"
# ) %>%
# arrange(desc(n_samples))

# cat("按项目代码统计：\n")
# print(sample_counts %>% head(20))

# cat(sprintf("\n总项目代码数：%d个\n", nrow(sample_counts)))
# cat(sprintf("总样本数：%d个\n", sum(sample_counts$n_samples)))

# Inspect the TCGA pan-cancer annotation file
# phenotype_file <- "/Volumes/RESEARCHER4T/data/xena/tcgapancan/TCGA_phenotype_denseDataOnlyDownload.tsv.gz"

# if (file.exists(phenotype_file)) {
# cat("\n加载TCGA phenotype注释...\n")
# library(data.table)
  
# phenotype <- fread(phenotype_file, nrows = 1000)
# cat("Phenotype列名：\n")
# print(names(phenotype))
# cat("\n示例数据：\n")
# print(head(phenotype[, 1:6], 5))
  
  # Find the cancer type corresponding to each sample ID
# }

