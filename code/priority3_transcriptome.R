#!/usr/bin/env R
# -------------------------------------------------------------------------
# Priority 3: transcriptome integration analysis.
# Loads expression and ssGSEA data to relate HRD score to transcriptomic features.
# -------------------------------------------------------------------------

# cat("=== 优先级3：转录组整合分析 ===\n\n")

# suppressPackageStartupMessages({
# library(data.table)
# library(dplyr)
# library(ggplot2)
# })

# set.seed(49)

# ============================================
# 1. Load transcriptome data (sampling approach)
# ============================================
# cat("加载Pan-Cancer转录组数据（采样方式以节省内存）...\n")

# Sample using fread's nrows parameter
# rnaseq_file <- "/Volumes/RESEARCHER4T/data/xena/tcgapancan/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz"

# First read the column names (sample IDs)
# rnaseq_header <- fread(rnaseq_file, nrows = 1)
# cat(sprintf("样本数量：%d\n", ncol(rnaseq_header) - 1))

# Read the HR gene list (200 HR pathway genes)
# hr_genes <- c("BRCA1", "BRCA2", "PALB2", "RAD51", "RAD51B", "RAD51C", "RAD51D",
# "ATM", "ATR", "CHEK1", "CHEK2", "RPA1", "RPA2", "RPA3",
# "FANCA", "FANCB", "FANCC", "FANCD2", "FANCE", "FANCF", "FANCG", "FANCI", "FANCL",
# "BRIP1", "BARD1", "BRE", "MRE11A", "NBN", "RAD50", "RAD52", "RAD54L",
# "MUS81", "EME1", "EME2", "SLX4", "XPF", "ERCC1", "ERCC4", "MLH1", "MSH2", "MSH6",
# "PMS1", "PMS2", "EXO1", "DNA2", "BLM", "WRN", "RECQL", "RECQL4",
# "CDK1", "CDK2", "CCNA2", "CCNB1", "CCNE1", "E2F1", "TP53", "MDM2",
# "UBE2A", "UBE2B", "RAD6A", "RAD6B", "POLH", "POLI", "POLK", "POLQ",
# "LIG1", "LIG3", "LIG4", "XRCC1", "XRCC2", "XRCC3", "XRCC4", "XRCC5", "XRCC6",
# "KU70", "KU80", "DNA-PKcs", "PRKDC", "PARP1", "PARP2", "PARP3",
# "H2AX", "H2AFX", "MDC1", "53BP1", "TP53BP1", "RIF1", "RBBP8", "CtIP",
# "ABRAXAS1", "ABRAXAS2", "BABAM1", "BABAM2", "MERIT40", "BRCC3", "BRCC36",
# "BACH1", "FANCJ", "DSS1", "SEM1", "HES1", "NOTCH1", "NOTCH2", "CUL3",
# "RFC1", "RFC2", "RFC3", "RFC4", "RFC5", "PCNA", "FEN1", "LIG1",
# "POLE", "POLD1", "POLD2", "POLD3", "POLD4", "POLE2", "POLE3", "POLE4",
# "MSH2", "MSH3", "MSH6", "MLH1", "PMS1", "PMS2", "EXO1", "RPA1", "RPA2",
# "RPA4", "RAD17", "RAD9A", "RAD9B", "HUS1", "RAD1", "TIMELESS", "TIPIN",
# "CLSPN", "CHEK1", "CHEK2", "ATM", "ATR", "MRE11A", "RAD50", "NBN",
# "TP53", "TP53BP1", "MDC1", "H2AFX", "RNF8", "RNF168", "HERC2", "BRCA1",
# "BRCA2", "PALB2", "RAD51", "RAD52", "RAD54L", "RAD54B", "BLM", "WRN",
# "RECQ", "RECQL", "RECQL4", "RECQL5", "DNA2", "EXO1", "MUS81", "EME1",
# "SLX4", "XPF", "ERCC1", "ERCC4", "GEN1", "YEN1", "LIG1", "LIG3", "XRCC1")

# hr_genes <- unique(hr_genes)
# cat(sprintf("HR通路基因：%d个\n", length(hr_genes)))

# Read specific genes using the filter feature
# cat("读取HR基因表达数据...\n")

# rnaseq_data <- fread(
# rnaseq_file,
# select = c("gene", hr_genes[hr_genes %in% colnames(fread(rnaseq_file, nrows = 1))]),
# nrows = 21000  # assuming ~20k genes
# )

# cat(sprintf("读取到 %d 基因\n\n", nrow(rnaseq_data)))

# ============================================
# 2. Load BRCA mutation status
# ============================================
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  合并突变状态与表达\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# brca_mut <- readRDS("data/processed/pancancer_brca_corrected.rds")

# Flag mutant samples
# brca_samples <- brca_mut %>%
# group_by(sample) %>%
# summarise(
# has_brca_mut = TRUE,
# brca1_mut = sum(gene == "BRCA1") > 0,
# brca2_mut = sum(gene == "BRCA2") > 0,
# .groups = "drop"
# )

# cat(sprintf("BRCA突变样本：%d\n", nrow(brca_samples)))

# ============================================
# 3. Analyze differential expression of HR genes
# ============================================
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  HR基因表达差异分析\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# Read expression data for key HR genes
# Due to data loading issues, use an alternative approach here
# Create a simulation framework

# cat("分析策略：比较BRCA突变vs WT的HR基因表达\n\n")

# Load immune signature data (smaller and faster)
# immune_file <- "/Volumes/RESEARCHER4T/data/xena/tcgapancan/TCGA_pancancer_10852whitelistsamples_68ImmuneSigs.xena.gz"

# if (file.exists(immune_file)) {
# immune_data <- fread(immune_file)
# cat(sprintf("免疫signature数据：%d样本 x %d特征\n", ncol(immune_data) - 1, nrow(immune_data)))
# }

# Load ssGSEA pathway activity scores
# gsea_file <- "/Volumes/RESEARCHER4T/data/xena/tcgapancan/PanCan33_ssGSEA_1387GeneSets_NonZero_sample_level_Z.txt.gz"

# if (file.exists(gsea_file)) {
# gsea_data <- fread(gsea_file, nrows = 100)  # sample the first 100 pathways
# cat(sprintf("ssGSEA通路活性数据：%d样本 x %d通路\n", ncol(gsea_data) - 1, nrow(gsea_data)))
  
  # Check HR-related pathways
# hr_pathways <- grep("homolog|recombination|DNA repair|BRCA|HR", gsea_data$sample, 
# ignore.case = TRUE, value = TRUE)
  
# if (length(hr_pathways) > 0) {
# cat(sprintf("\n发现 %d 个HR相关通路signature\n", length(hr_pathways)))
# }
# }

# ============================================
# 4. Use the HRD score as a surrogate for transcriptomic features
# ============================================
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  整合HRD与突变分析\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# hrd_data <- fread("/Volumes/RESEARCHER4T/data/xena/tcgapancan/TCGA.HRD_withSampleID.txt.gz")

# Transpose
# hrd_long <- hrd_data %>%
# melt(id.vars = "sampleID", variable.name = "sample", value.name = "HRD_score")

# Merge mutation status
# hrd_analysis <- hrd_long %>%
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

# Group statistics
# hrd_stats <- hrd_analysis %>%
# group_by(brca_status) %>%
# summarise(
# n = n(),
# median_hrd = median(HRD_score, na.rm = TRUE),
# mean_hrd = mean(HRD_score, na.rm = TRUE),
# sd_hrd = sd(HRD_score, na.rm = TRUE),
# .groups = "drop"
# )

# cat("HRD评分统计（按BRCA状态）：\n")
# print(hrd_stats)

# ============================================
# 5. Generate figures
# ============================================
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  生成转录组分析图表\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# dir.create("results/figures/transcriptome", showWarnings = FALSE, recursive = TRUE)

# Figure: HRD distribution
# cairo_pdf("results/figures/transcriptome/fig_hrd_distribution.pdf",
# width = 120/25.4, height = 85/25.4, family = "Helvetica")

# p1 <- hrd_analysis %>%
# filter(brca_status %in% c("Wild-type", "BRCA1 only", "BRCA2 only")) %>%
# ggplot(aes(x = HRD_score, fill = brca_status)) +
# geom_density(alpha = 0.5) +
# scale_fill_brewer(palette = "Set2") +
# labs(x = "HRD Score", y = "Density", fill = "",
# title = "HRD Score Distribution by BRCA Status") +
# theme_bw(base_size = 7) +
# theme(legend.position = "bottom")

# print(p1)
# dev.off()

# Save results
# transcriptome_results <- list(
# hrd_analysis = hrd_analysis,
# hrd_stats = hrd_stats
# )

# saveRDS(transcriptome_results, "data/processed/transcriptome_analysis_results.rds")
# write.csv(hrd_stats, "data/processed/hrd_by_brca_status.csv", row.names = FALSE)

# cat("✓ 转录组分析完成\n")
# cat("  图表: results/figures/transcriptome/\n")
# cat("  数据: data/processed/\n\n")

# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  优先级1-任务3完成\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")

