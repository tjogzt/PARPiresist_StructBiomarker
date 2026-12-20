#!/usr/bin/env R
# -------------------------------------------------------------------------
# Extract all TCGA-OV BRCA missense mutations.
# Reads MAF files, classifies mutations, and exports per-gene lists.
# -------------------------------------------------------------------------

# cat("=== 提取TCGA-OV所有BRCA错义突变 ===\n\n")

# library(data.table)

# Read all MAF files
# maf_dir <- "GDCdata/TCGA-OV/Simple_Nucleotide_Variation/Masked_Somatic_Mutation"
# maf_files <- list.files(maf_dir, pattern = "\\.maf\\.gz$", full.names = TRUE, recursive = TRUE)

# cat(sprintf("找到%d个MAF文件\n", length(maf_files)))

# Batch read
# all_maf <- lapply(maf_files, function(f) {
# tryCatch({
# fread(f, header = TRUE, comment.char = "#", 
# select = c("Hugo_Symbol", "Entrez_Gene_Id", "Center", "NCBI_Build",
# "Chromosome", "Start_Position", "End_Position", "Strand",
# "Variant_Classification", "Variant_Type", "Reference_Allele",
# "Tumor_Seq_Allele1", "Tumor_Seq_Allele2", "Tumor_Sample_Barcode",
# "Protein_Change", "HGVSp_Short", "HGVSc"),
# showProgress = FALSE)
# }, error = function(e) NULL)
# })

# Combine
# maf <- rbindlist(all_maf, use.names = TRUE)
# cat(sprintf("总突变数：%d\n", nrow(maf)))

# Extract BRCA mutations
# brca_mutations <- maf[Hugo_Symbol %in% c("BRCA1", "BRCA2")]
# cat(sprintf("BRCA突变总数：%d\n", nrow(brca_mutations)))

# Classify and count
# cat("\n按基因和类型分布：\n")
# print(table(brca_mutations$Hugo_Symbol, brca_mutations$Variant_Classification))

# Extract missense mutations
# brca_missense <- brca_mutations[Variant_Classification == "Missense_Mutation"]
# cat(sprintf("\n错义突变数：%d\n", nrow(brca_missense)))
# print(table(brca_missense$Hugo_Symbol))

# Extract unique missense mutations
# unique_missense <- unique(brca_missense[, .(Hugo_Symbol, HGVSp_Short)])
# unique_missense <- unique_missense[!is.na(HGVSp_Short) & HGVSp_Short != ""]

# cat(sprintf("\n唯一错义突变：%d个\n", nrow(unique_missense)))

# Split by gene
# brca1_missense <- unique_missense[Hugo_Symbol == "BRCA1"]
# brca2_missense <- unique_missense[Hugo_Symbol == "BRCA2"]

# cat(sprintf("  BRCA1: %d个\n", nrow(brca1_missense)))
# cat(sprintf("  BRCA2: %d个\n", nrow(brca2_missense)))

# Show the mutation list
# cat("\nBRCA1错义突变：\n")
# print(sort(brca1_missense$HGVSp_Short))

# cat("\nBRCA2错义突变：\n")
# print(sort(brca2_missense$HGVSp_Short))

# Save results
# saveRDS(brca_mutations, "data/processed/tcga_ov_brca_all_mutations.rds")
# saveRDS(unique_missense, "data/processed/tcga_ov_brca_unique_missense.rds")

# Generate CSV
# write.csv(unique_missense[order(Hugo_Symbol, HGVSp_Short)], 
# "data/processed/tcga_ov_brca_missense_list.csv", row.names = FALSE)

# cat("\n✓ 结果已保存\n")
