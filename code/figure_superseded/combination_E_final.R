#!/usr/bin/env R# Combination E - final fixed version

cat("============================================================================\n")
cat("=== 组合E分析（最终版） ===\n")
cat("============================================================================\n\n")
cat(sprintf("开始时间: %s\n\n", date()))

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(pROC)
  library(tidyr)
})
set.seed(49)

dir.create("results/figures/combination_E", showWarnings = FALSE, recursive = TRUE)

# ============================================================================
# PART 1: TMB analysis
# ============================================================================
cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
cat("PART 1: 肿瘤突变负荷(TMB)分析\n")
cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

t1_start <- Sys.time()

# 1.1 Load MC3 data
cat("1.1 加载TCGA突变数据...\n")

mc3_file <- "/Volumes/RESEARCHER4T/data/xena/tcgapancan/mc3.v0.2.8.PUBLIC.xena.gz"

if (file.exists(mc3_file)) {
  cat("   读取MC3数据（前200万行）...\n")
  mc3_raw <- fread(mc3_file, nrows = 2000000)
  
  cat(sprintf("   总记录: %d\n", nrow(mc3_raw)))
  cat("   列名:\n")
  print(colnames(mc3_raw))
  
} else {
  cat("   错误: MC3文件不存在\n")
}

# Save Part 1 results (even if empty)
part1_results <- list(mc3_available = file.exists(mc3_file))
saveRDS(part1_results, "data/processed/partE1_tmb_analysis.rds")

cat(sprintf("\n✓ Part 1完成 (%.1f分钟)\n\n", 
            difftime(Sys.time(), t1_start, units = "mins")))

# ============================================================================
# PART 2: Clinical cohort stratification
# ============================================================================
cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
cat("PART 2: 临床队列分层分析\n")
cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

t2_start <- Sys.time()

cat("2.1 加载数据...\n")

phenotype <- fread("/Volumes/RESEARCHER4T/data/xena/tcgapancan/TCGA_phenotype_denseDataOnlyDownload.tsv.gz")
brca_mutations <- readRDS("data/processed/pancancer_brca_corrected.rds")

cat(sprintf("   Phenotype: %d样本\n", nrow(phenotype)))
cat(sprintf("   BRCA突变: %d记录\n", nrow(brca_mutations)))

# 2.2 BRCA mutation spectra by cancer type
cat("\n2.2 各癌种BRCA突变谱...\n")

cancer_brca_summary <- brca_mutations %>%
  left_join(phenotype[, c("sample", "_primary_disease")], by = "sample") %>%
  group_by(`_primary_disease`) %>%
  summarise(
    n_mutations = n(),
    n_BRCA1 = sum(gene == "BRCA1"),
    n_BRCA2 = sum(gene == "BRCA2"),
    .groups = "drop"
  ) %>%
  arrange(desc(n_mutations))

cat("\n各癌种BRCA突变分布:\n")
print(head(cancer_brca_summary, 10))

# 2.3 Age and sex stratification
cat("\n2.3 年龄性别分层分析...\n")

clinical_stratified <- brca_mutations %>%
  left_join(phenotype, by = "sample")

# Age stratification statistics
if ("age_at_initial_pathologic_diagnosis" %in% colnames(clinical_stratified)) {
  age_brca <- clinical_stratified %>%
    filter(!is.na(age_at_initial_pathologic_diagnosis)) %>%
    mutate(age_group = case_when(
      age_at_initial_pathologic_diagnosis < 50 ~ "<50",
      age_at_initial_pathologic_diagnosis < 65 ~ "50-65",
      TRUE ~ ">=65"
    )) %>%
    group_by(age_group, gene) %>%
    summarise(n = n(), .groups = "drop")
  
  cat("\n年龄分层:\n")
  print(age_brca)
}

# Sex stratification
if ("gender" %in% colnames(clinical_stratified)) {
  gender_brca <- clinical_stratified %>%
    filter(!is.na(gender)) %>%
    group_by(gender, gene) %>%
    summarise(n = n(), .groups = "drop")
  
  cat("\n性别分层:\n")
  print(gender_brca)
}

# Save Part 2
part2_results <- list(
  cancer_brca_summary = cancer_brca_summary,
  age_brca = if (exists("age_brca")) age_brca else NULL,
  gender_brca = if (exists("gender_brca")) gender_brca else NULL
)

saveRDS(part2_results, "data/processed/partE2_clinical_stratification.rds")

cat(sprintf("\n✓ Part 2完成 (%.1f分钟)\n\n", 
            difftime(Sys.time(), t2_start, units = "mins")))

# ============================================================================
# PART 3: Pharmacogenomics
# ============================================================================
cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
cat("PART 3: 药物基因组学深入分析\n")
cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

t3_start <- Sys.time()

cat("3.1 加载GDSC数据...\n")

gdsc <- readRDS("/Volumes/RESEARCHER4T/GDSC2_updated.rds")
drugs <- drugInfo(gdsc)

cat(sprintf("   药物数: %d\n", nrow(drugs)))

# 3.2 DDR drugs
cat("\n3.2 筛选DDR药物...\n")

ddr_keywords <- c("parp", "platinum", "cisplatin", "DNA", "TOP", "ATR", "CHK", "WEE1")

all_ddr_drugs <- drugs %>%
  filter(grepl(paste(ddr_keywords, collapse = "|"), 
               paste(DRUG_NAME, TARGET, TARGET_PATHWAY), ignore.case = TRUE))

cat(sprintf("   DDR药物: %d个\n", nrow(all_ddr_drugs)))

# 3.3 BRCA mutant cell lines
cat("\n3.3 识别BRCA突变细胞系...\n")

mut_data <- molecularProfiles(gdsc, 'mutation')
brca_mat <- assay(mut_data[c("BRCA1", "BRCA2"), ])

brca_status <- data.frame(
  cell_id = colnames(brca_mat),
  BRCA1_mut = brca_mat["BRCA1", ] != "wt",
  BRCA2_mut = brca_mat["BRCA2", ] != "wt",
  stringsAsFactors = FALSE
) %>%
  mutate(BRCA_mut = BRCA1_mut | BRCA2_mut)

cat(sprintf("   BRCA突变细胞系: %d个\n", sum(brca_status$BRCA_mut)))

# 3.4 Multi-drug sensitivity analysis
cat("\n3.4 多药敏感性分析...\n")

sens_info <- sensitivityInfo(gdsc)
sens_profiles <- sensitivityProfiles(gdsc)

sens_combined <- cbind(sens_info, sens_profiles) %>%
  filter(treatmentid %in% all_ddr_drugs$DRUG_NAME)

cat(sprintf("   DDR药物测试次数: %d\n", nrow(sens_combined)))

# Merge BRCA status
sens_brca <- sens_combined %>%
  left_join(brca_status, by = "cell_id") %>%
  mutate(BRCA_mut = ifelse(is.na(BRCA_mut), FALSE, BRCA_mut))

# Per-drug analysis
multi_drug_results <- lapply(unique(sens_brca$treatmentid), function(drug) {
  
  drug_data <- sens_brca %>%
    filter(treatmentid == drug, is.finite(ic50_recomputed))
  
  if (nrow(drug_data) < 10) return(NULL)
  
  mut_ic50 <- drug_data$ic50_recomputed[drug_data$BRCA_mut]
  wt_ic50 <- drug_data$ic50_recomputed[!drug_data$BRCA_mut]
  
  if (length(mut_ic50) < 3 || length(wt_ic50) < 3) return(NULL)
  
  test_result <- tryCatch(
    wilcox.test(mut_ic50, wt_ic50),
    error = function(e) NULL
  )
  
  if (is.null(test_result)) return(NULL)
  
  data.frame(
    Drug = drug,
    n_mut = length(mut_ic50),
    n_wt = length(wt_ic50),
    median_mut = median(mut_ic50),
    median_wt = median(wt_ic50),
    fold_diff = median(wt_ic50) / median(mut_ic50),
    p_value = test_result$p.value,
    stringsAsFactors = FALSE
  )
  
}) %>% bind_rows() %>%
  arrange(p_value) %>%
  mutate(fdr = p.adjust(p_value, method = "fdr"))

cat(sprintf("\n   分析药物: %d个\n", nrow(multi_drug_results)))
cat(sprintf("   显著差异(FDR<0.1): %d个\n", sum(multi_drug_results$fdr < 0.1, na.rm = TRUE)))

cat("\nTop 15药物:\n")
print(head(multi_drug_results[, c("Drug", "fold_diff", "p_value", "fdr")], 15))

# Save Part 3
part3_results <- list(
  all_ddr_drugs = all_ddr_drugs,
  multi_drug_results = multi_drug_results
)

saveRDS(part3_results, "data/processed/partE3_drug_genomics.rds")

cat(sprintf("\n✓ Part 3完成 (%.1f分钟)\n\n", 
            difftime(Sys.time(), t3_start, units = "mins")))

# ============================================================================
# Generate figures
# ============================================================================
cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
cat("生成图表\n")
cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# Figure 1: BRCA mutations by cancer type
cairo_pdf("results/figures/combination_E/fig_cancer_brca_spectrum.pdf",
          width = 120/25.4, height = 80/25.4, family = "Helvetica")

p1 <- cancer_brca_summary %>%
  head(12) %>%
  mutate(Cancer = abbreviate(`_primary_disease`, minlength = 18)) %>%
  ggplot(aes(x = reorder(Cancer, n_mutations), y = n_mutations, fill = n_BRCA1/n_mutations)) +
  geom_bar(stat = "identity", width = 0.6) +
  coord_flip() +
  scale_fill_gradient(low = "#377EB8", high = "#E41A1C", name = "BRCA1\nproportion") +
  labs(x = "", y = "Total BRCA Mutations",
       title = "BRCA Mutation Spectrum Across Cancer Types") +
  theme_bw(base_size = 6) +
  theme(legend.position = "bottom")

print(p1)
dev.off()

# Figure 2: Age stratification
if (exists("age_brca")) {
  cairo_pdf("results/figures/combination_E/fig_age_stratification.pdf",
            width = 80/25.4, height = 60/25.4, family = "Helvetica")
  
  p2 <- age_brca %>%
    ggplot(aes(x = age_group, y = n, fill = gene)) +
    geom_bar(stat = "identity", position = "dodge", width = 0.6) +
    scale_fill_manual(values = c("BRCA1" = "#E41A1C", "BRCA2" = "#377EB8")) +
    labs(x = "Age Group", y = "Number of Mutations",
         title = "BRCA Mutations by Age", fill = "Gene") +
    theme_bw(base_size = 7) +
    theme(legend.position = "bottom")
  
  print(p2)
  dev.off()
}

# Figure 3: DDR drug sensitivity
if (nrow(multi_drug_results) > 0) {
  cairo_pdf("results/figures/combination_E/fig_ddr_sensitivity.pdf",
            width = 140/25.4, height = 100/25.4, family = "Helvetica")
  
  p3 <- multi_drug_results %>%
    filter(fdr < 0.2) %>%
    head(20) %>%
    mutate(Drug = abbreviate(Drug, minlength = 18),
           sig = fdr < 0.1) %>%
    ggplot(aes(x = reorder(Drug, fold_diff), y = log2(fold_diff), fill = sig)) +
    geom_bar(stat = "identity", width = 0.6) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
    coord_flip() +
    scale_fill_manual(values = c("FALSE" = "gray60", "TRUE" = "#E41A1C")) +
    labs(x = "", y = "log2(Fold Difference)", fill = "FDR < 0.1",
         title = "DDR Drug Sensitivity: BRCA Mut vs WT") +
    theme_bw(base_size = 6) +
    theme(legend.position = "bottom")
  
  print(p3)
  dev.off()
}

# ============================================================================
# Done
# ============================================================================
cat("\n")
cat("============================================================================\n")
cat("=== 组合E分析完成 ===\n")
cat("============================================================================\n\n")

cat("📊 分析总结:\n\n")

cat("Part 1 - TMB分析:\n")
cat("  • 由于文件限制跳过\n")

cat("\nPart 2 - 临床分层:\n")
cat(sprintf("  • 癌种数: %d\n", n_distinct(cancer_brca_summary$`_primary_disease`)))
cat(sprintf("  • 总突变: %d\n", sum(cancer_brca_summary$n_mutations)))

cat("\nPart 3 - 药物基因组学:\n")
cat(sprintf("  • DDR药物: %d个\n", nrow(all_ddr_drugs)))
cat(sprintf("  • 分析药物: %d个\n", nrow(multi_drug_results)))
cat(sprintf("  • 显著差异: %d个\n", sum(multi_drug_results$fdr < 0.1, na.rm = TRUE)))

cat("\n✅ 组合E完成\n")
cat("保存位置: data/processed/partE*.rds\n")
cat("图表位置: results/figures/combination_E/\n")
cat(sprintf("\n结束时间: %s\n", date()))

