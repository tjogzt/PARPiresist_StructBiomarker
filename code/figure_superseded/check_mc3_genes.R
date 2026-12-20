#!/usr/bin/env R
# -------------------------------------------------------------------------
# Check gene names in the MC3 data.
# Searches for BRCA-related genes and alternative naming.
# -------------------------------------------------------------------------

# cat("=== 检查MC3数据基因名称 ===\n\n")

# library(data.table)

# mc3_file <- "/Volumes/RESEARCHER4T/data/xena/tcgapancan/mc3.v0.2.8.PUBLIC.nonsilentGene.xena.gz"
# mc3 <- fread(mc3_file)

# Check gene names
# all_genes <- mc3$sample

# Search for BRCA-related genes
# brca_pattern <- grep("BRCA", all_genes, value = TRUE, ignore.case = TRUE)

# cat("包含'BRCA'的基因名：\n")
# print(brca_pattern)

# Check for other possible names
# if (length(brca_pattern) == 0) {
# cat("\n未找到BRCA，显示前20个基因：\n")
# print(head(all_genes, 20))
# }

