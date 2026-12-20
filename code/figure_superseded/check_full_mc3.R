#!/usr/bin/env R
# -------------------------------------------------------------------------
# Check the full MC3 mutation data file.
# Verifies format (MAF vs BED) and inspects the first rows.
# -------------------------------------------------------------------------

# cat("=== 检查完整MC3突变数据 ===\n\n")

# library(data.table)

# Try reading the full MC3 file
# mc3_full_file <- "/Volumes/RESEARCHER4T/data/xena/tcgapancan/mc3.v0.2.8.PUBLIC.xena.gz"

# cat("检查完整MC3文件...\n")
# cat(sprintf("文件大小：%.1f MB\n\n", file.size(mc3_full_file) / 1024^2))

# Read the first 100 lines
# mc3_head <- fread(mc3_full_file, nrows = 50)

# cat("数据列名：\n")
# print(names(mc3_head))

# cat("\n数据前几行：\n")
# print(head(mc3_head, 3))

# Check whether it is BED format (genomic coordinates)
# if ("gene" %in% names(mc3_head) | "Gene" %in% names(mc3_head)) {
# cat("\n检测到基因列\n")
# all_genes <- if ("gene" %in% names(mc3_head)) mc3_head$gene else mc3_head$Gene
# brca_genes <- grep("BRCA", all_genes, value = TRUE, ignore.case = TRUE)
# cat("BRCA基因：", paste(unique(brca_genes), collapse = ", "), "\n")
# }

