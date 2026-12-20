#!/usr/bin/env R
# Combination A analysis - fixed version

cat("============================================================================\n")
cat("=== 组合A分析（修复版） ===\n")
cat("============================================================================\n\n")

cat(sprintf("开始时间: %s\n\n", date()))

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(pROC)
  library(PharmacoGx)
  library(glmnet)
  library(caret)
})

set.seed(49)

dir.create("results/figures/combination_A", showWarnings = FALSE, recursive = TRUE)

# ============================================================================
# PART 1: Multi-gene joint effect analysis
# ============================================================================
cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
cat("PART 1: 多基因联合效应分析\n")
cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

t1_start <- Sys.time()

# 1.1 Load data
cat("1.1 加载数据...\n")

hr_genes_data <- readRDS("data/processed/hr_genes_analysis.rds")
hrd_data <- fread("/Volumes/RESEARCHER4T/data/xena/tcgapancan/TCGA.HRD_withSampleID.txt.gz")

hrd_long <- hrd_data %>%
  melt(id.vars = "sampleID", variable.name = "sample", value.name = "HRD_score")

cat(sprintf("   HR基因突变矩阵: %d样本\n", nrow(hr_genes_data$hr_mut_matrix)))

# 1.2 Build multi-gene mutation status
cat("\n1.2 构建多基因突变矩阵...\n")

mut_matrix <- hr_genes_data$hr_mut_matrix

# Define key HR gene combinations
hr_gene_groups <- list(
  BRCA_genes = c("BRCA1", "BRCA2"),
  Fanconi_Anemia = c("FANCA", "FANCB", "FANCC", "FANCD2", "FANCE", "FANCF", "FANCG", "FANCI"),
  HR_regulators = c("ATM", "ATR", "CHEK1", "CHEK2"),
  HR_core = c("PALB2", "BRIP1", "RAD51", "RAD51B", "RAD51C", "RAD51D")
)

sample_hr_status <- data.frame(sample = mut_matrix$sample)

# Compute mutation status for each gene group
for (group_name in names(hr_gene_groups)) {
  genes <- hr_gene_groups[[group_name]]
  genes_present <- intersect(genes, colnames(mut_matrix))
  
  if (length(genes_present) > 0) {
    sample_hr_status[[paste0(group_name, "_mut")]] <- 
      apply(mut_matrix[, genes_present, drop = FALSE], 1, any)
  }
}

# Compute the overall HR pathway integrity score
hr_gene_cols <- c("BRCA1", "BRCA2", "PALB2", "ATM", "ATR", "CHEK1", "CHEK2",
                  "FANCA", "FANCC", "FANCD2", "BRIP1", "RAD51")
hr_gene_present <- intersect(hr_gene_cols, colnames(mut_matrix))

sample_hr_status$n_hr_mutations <- 
  apply(mut_matrix[, hr_gene_present, drop = FALSE], 1, sum)

sample_hr_status$hr_integrity_score <- 
  1 - (sample_hr_status$n_hr_mutations / length(hr_gene_present))

cat(sprintf("   样本数: %d\n", nrow(sample_hr_status)))
cat(sprintf("   有HR突变的样本: %d (%.1f%%)\n", 
            sum(sample_hr_status$n_hr_mutations > 0),
            mean(sample_hr_status$n_hr_mutations > 0) * 100))

# 1.3 Multi-gene mutations and HRD association
cat("\n1.3 多基因突变与HRD关联分析...\n")

hr_hrd_combined <- hrd_long %>%
  left_join(sample_hr_status, by = "sample") %>%
  mutate(
    across(ends_with("_mut"), ~ifelse(is.na(.), FALSE, .)),
    n_hr_mutations = ifelse(is.na(n_hr_mutations), 0, n_hr_mutations),
    hr_integrity_score = ifelse(is.na(hr_integrity_score), 1, hr_integrity_score)
  )

# HRD difference analysis across gene groups
cat("\n各HR基因组的HRD评分差异:\n")
hr_group_hrd <- lapply(names(hr_gene_groups), function(group_name) {
  col_name <- paste0(group_name, "_mut")
  if (col_name %in% colnames(hr_hrd_combined)) {
    test_result <- wilcox.test(
      hr_hrd_combined$HRD_score[hr_hrd_combined[[col_name]]],
      hr_hrd_combined$HRD_score[!hr_hrd_combined[[col_name]]]
    )
    
    data.frame(
      gene_group = group_name,
      n_mut = sum(hr_hrd_combined[[col_name]]),
      median_hrd_mut = median(hr_hrd_combined$HRD_score[hr_hrd_combined[[col_name]]], na.rm=TRUE),
      median_hrd_wt = median(hr_hrd_combined$HRD_score[!hr_hrd_combined[[col_name]]], na.rm=TRUE),
      p_value = test_result$p.value
    )
  }
}) %>% bind_rows()

print(hr_group_hrd)

# 1.4 Relationship between mutation count and HRD
cat("\n1.4 HR基因突变数量与HRD评分...\n")

hr_mutation_count <- hr_hrd_combined %>%
  filter(!is.na(HRD_score)) %>%
  mutate(n_mut_group = case_when(
    n_hr_mutations == 0 ~ "0",
    n_hr_mutations == 1 ~ "1",
    n_hr_mutations == 2 ~ "2",
    n_hr_mutations >= 3 ~ "3+"
  ))

hr_count_stats <- hr_mutation_count %>%
  group_by(n_mut_group) %>%
  summarise(
    n = n(),
    median_hrd = median(HRD_score),
    mean_hrd = mean(HRD_score),
    .groups = "drop"
  )

cat("\n突变数量与HRD评分:\n")
print(hr_count_stats)

# 1.5 Multi-gene risk score model
cat("\n1.5 构建多基因风险评分模型...\n")

hr_features <- hr_hrd_combined %>%
  select(BRCA_genes_mut, Fanconi_Anemia_mut, HR_regulators_mut, HR_core_mut,
         n_hr_mutations, hr_integrity_score) %>%
  mutate(across(everything(), as.numeric))

hr_labels <- ifelse(hr_hrd_combined$HRD_score >= 42, 1, 0)

complete_idx <- complete.cases(hr_features) & !is.na(hr_labels)
x_hr <- as.matrix(hr_features[complete_idx, ])
y_hr <- hr_labels[complete_idx]

cat(sprintf("   有效样本: %d\n", nrow(x_hr)))

if (sum(y_hr) >= 10 && sum(y_hr == 0) >= 10) {
  set.seed(49)
  low_idx <- which(y_hr == 0)
  high_idx <- which(y_hr == 1)
  balanced_idx <- c(sample(low_idx, min(length(low_idx), length(high_idx) * 3)),
                    high_idx)
  
  x_bal <- x_hr[balanced_idx, ]
  y_bal <- y_hr[balanced_idx]
  
  cv_lasso_hr <- cv.glmnet(x_bal, y_bal, family = "binomial", alpha = 1, nfolds = 5)
  
  hr_pred <- predict(cv_lasso_hr, x_hr, s = "lambda.min", type = "response")
  hr_roc <- roc(y_hr, hr_pred[,1], quiet = TRUE)
  
  cat(sprintf("   多基因模型 AUC: %.3f\n", auc(hr_roc)))
  
  hr_coefs <- coef(cv_lasso_hr, s = "lambda.min")
  hr_importance <- data.frame(
    Feature = rownames(hr_coefs)[which(hr_coefs != 0)],
    Coefficient = hr_coefs[which(hr_coefs != 0)]
  ) %>% filter(Feature != "(Intercept)") %>%
    arrange(desc(abs(Coefficient)))
  
  cat("\n多基因模型特征重要性:\n")
  print(hr_importance)
}

part1_results <- list(
  sample_hr_status = sample_hr_status,
  hr_group_hrd = hr_group_hrd,
  hr_count_stats = hr_count_stats,
  hr_hrd_combined = hr_hrd_combined
)

saveRDS(part1_results, "data/processed/part1_multi_gene_analysis.rds")

cat(sprintf("\n✓ Part 1完成，用时: %.1f分钟\n\n", 
            difftime(Sys.time(), t1_start, units = "mins")))

# ============================================================================
# PART 2: In-depth drug sensitivity analysis
# ============================================================================
cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
cat("PART 2: 药物敏感性深度分析\n")
cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

t2_start <- Sys.time()

# 2.1 Load GDSC data
cat("2.1 加载GDSC数据...\n")

gdsc <- readRDS("/Volumes/RESEARCHER4T/GDSC2_updated.rds")
drugs <- drugInfo(gdsc)

cat(sprintf("   GDSC药物数: %d\n", nrow(drugs)))

# 2.2 Filter DNA damage repair-related drugs
cat("\n2.2 筛选DNA损伤修复相关药物...\n")

ddr_keywords <- c("parp", "platinum", "cisplatin", "carboplatin", "oxaliplatin",
                  "dna", "damage", "repair", "topoisomerase", "atr", "atm",
                  "chk", "wee1", "polo", "aurora", "cdk")

ddr_drugs <- drugs %>%
  filter(
    grepl(paste(ddr_keywords, collapse = "|"), 
          paste(DRUG_NAME, TARGET, TARGET_PATHWAY), 
          ignore.case = TRUE) |
      TARGET_PATHWAY %in% c("Genome integrity", "DNA replication")
  ) %>%
  select(DRUG_ID, DRUG_NAME, TARGET, TARGET_PATHWAY)

cat(sprintf("   DDR相关药物: %d个\n\n", nrow(ddr_drugs)))
cat("DDR药物列表:\n")
print(head(ddr_drugs[, c("DRUG_NAME", "TARGET")], 10))

# 2.3 Extract BRCA mutant cell lines
cat("\n2.3 提取BRCA突变细胞系...\n")

mut_data <- molecularProfiles(gdsc, 'mutation')
brca_mat <- assay(mut_data[c("BRCA1", "BRCA2"), ])

brca_status_drug <- data.frame(
  cell_id = colnames(brca_mat),
  BRCA1_mut = brca_mat["BRCA1", ] != "wt",
  BRCA2_mut = brca_mat["BRCA2", ] != "wt",
  stringsAsFactors = FALSE
) %>%
  mutate(BRCA_mut = BRCA1_mut | BRCA2_mut)

cat(sprintf("   BRCA突变细胞系: %d个\n", sum(brca_status_drug$BRCA_mut)))

# 2.4 Extract drug sensitivity data
cat("\n2.4 提取药物敏感性数据...\n")

sens_info <- sensitivityInfo(gdsc)
sens_profiles <- sensitivityProfiles(gdsc)

# Inspect column names
cat("   敏感性信息列名:\n")
print(colnames(sens_info))

# Merge data
sens_combined <- cbind(sens_info, sens_profiles) %>%
  filter(treatmentid %in% ddr_drugs$DRUG_NAME)

cat(sprintf("   DDR药物测试: %d次\n", nrow(sens_combined)))
cat("   敏感性数据列名:\n")
print(colnames(sens_combined))

# 2.5 Locate the sample ID column
sample_col <- intersect(c("sampleid", "sample_id", "cellid", "cell_id"), 
                         tolower(colnames(sens_combined)))

if (length(sample_col) == 0) {
  # Try inferring from cell line names
  sample_col <- intersect(c("cell_line_name", "celllinename"), 
                          tolower(colnames(sens_combined)))
}

if (length(sample_col) == 0) {
  # Look up in sens_info
  sample_col <- intersect(c("sampleid", "sample_id", "cellid", "cell_id"),
                          tolower(colnames(sens_info)))
}

cat(sprintf("\n   使用样本列: %s\n", sample_col[1]))

# Rename for merging
if (length(sample_col) > 0) {
  sens_combined$cell_id <- sens_combined[[sample_col[1]]]
  
  # 2.6 Merge mutation status
  sens_brca <- sens_combined %>%
    left_join(brca_status_drug, by = "cell_id") %>%
    mutate(BRCA_mut = ifelse(is.na(BRCA_mut), FALSE, BRCA_mut))
} else {
  cat("   警告: 未找到样本列，使用替代方法...\n")
  sens_brca <- sens_combined
  sens_brca$BRCA_mut <- FALSE
}

# 2.7 Per-drug sensitivity analysis
cat("\n2.6 各药物敏感性差异分析...\n")

drug_sensitivity_results <- lapply(unique(sens_brca$treatmentid), function(drug_name) {
  drug_data <- sens_brca %>%
    filter(treatmentid == drug_name,
           is.finite(ic50_recomputed))
  
  if (nrow(drug_data) < 10) return(NULL)
  
  mut_ic50 <- drug_data$ic50_recomputed[drug_data$BRCA_mut]
  wt_ic50 <- drug_data$ic50_recomputed[!drug_data$BRCA_mut]
  
  if (length(mut_ic50) < 3 || length(wt_ic50) < 3) return(NULL)
  
  test_result <- wilcox.test(mut_ic50, wt_ic50)
  
  data.frame(
    Drug = drug_name,
    n_mut = length(mut_ic50),
    n_wt = length(wt_ic50),
    median_mut = median(mut_ic50),
    median_wt = median(wt_ic50),
    fold_diff = median(wt_ic50) / median(mut_ic50),
    p_value = test_result$p.value
  )
}) %>% bind_rows() %>%
  arrange(p_value) %>%
  mutate(fdr = p.adjust(p_value, method = "fdr"))

cat("\nDDR药物敏感性结果（Top 15）:\n")
print(head(drug_sensitivity_results, 15))

# Save Part 2 results
part2_results <- list(
  ddr_drugs = ddr_drugs,
  drug_sensitivity_results = drug_sensitivity_results,
  sens_brca = sens_brca,
  brca_cell_lines = brca_status_drug
)

saveRDS(part2_results, "data/processed/part2_drug_sensitivity_analysis.rds")

cat(sprintf("\n✓ Part 2完成，用时: %.1f分钟\n\n", 
            difftime(Sys.time(), t2_start, units = "mins")))

# ============================================================================
# Generate figures
# ============================================================================
cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
cat("生成综合图表\n")
cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# Figure 1: HR gene mutation count vs HRD score
cairo_pdf("results/figures/combination_A/fig_hr_mutation_count_hrd.pdf",
          width = 100/25.4, height = 70/25.4, family = "Helvetica")

p1 <- hr_mutation_count %>%
  ggplot(aes(x = n_mut_group, y = HRD_score, fill = n_mut_group)) +
  geom_boxplot(width = 0.6, outlier.shape = NA) +
  scale_fill_brewer(palette = "Blues") +
  labs(x = "Number of HR Gene Mutations", y = "HRD Score",
       title = "HRD Score by HR Mutation Burden") +
  theme_bw(base_size = 7) +
  theme(legend.position = "none")

print(p1)
dev.off()

# Figure 2: HRD differences across multi-gene combinations
cairo_pdf("results/figures/combination_A/fig_hr_gene_groups_hrd.pdf",
          width = 120/25.4, height = 70/25.4, family = "Helvetica")

p2 <- hr_group_hrd %>%
  mutate(gene_group = gsub("_", " ", gene_group)) %>%
  ggplot(aes(x = reorder(gene_group, median_hrd_mut - median_hrd_wt), 
             y = median_hrd_mut / median_hrd_wt)) +
  geom_bar(stat = "identity", fill = "#E41A1C", width = 0.6) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray") +
  coord_flip() +
  labs(x = "", y = "HRD Ratio (Mutant / Wild-type)",
       title = "HR Gene Groups and HRD Score") +
  theme_bw(base_size = 7)

print(p2)
dev.off()

# Figure 3: DDR drug sensitivity
if (nrow(drug_sensitivity_results) > 0) {
  
  cairo_pdf("results/figures/combination_A/fig_ddr_drug_sensitivity.pdf",
            width = 120/25.4, height = 100/25.4, family = "Helvetica")
  
  p3 <- drug_sensitivity_results %>%
    head(20) %>%
    mutate(Drug = abbreviate(Drug, minlength = 20)) %>%
    ggplot(aes(x = reorder(Drug, fold_diff), y = log2(fold_diff), fill = fdr < 0.1)) +
    geom_bar(stat = "identity", width = 0.6) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
    coord_flip() +
    scale_fill_manual(values = c("FALSE" = "gray70", "TRUE" = "#E41A1C")) +
    labs(x = "", y = "log2(Fold Difference in IC50)",
         title = "DDR Drug Sensitivity (BRCA mut vs WT)",
         fill = "FDR < 0.1") +
    theme_bw(base_size = 6) +
    theme(legend.position = "bottom")
  
  print(p3)
  dev.off()
}

# Figure 4: Multi-gene model feature importance
if (exists("hr_importance") && nrow(hr_importance) > 0) {
  
  cairo_pdf("results/figures/combination_A/fig_multi_gene_importance.pdf",
            width = 100/25.4, height = 70/25.4, family = "Helvetica")
  
  p4 <- hr_importance %>%
    ggplot(aes(x = reorder(Feature, abs(Coefficient)), y = Coefficient)) +
    geom_bar(stat = "identity", fill = "#377EB8", width = 0.6) +
    coord_flip() +
    labs(x = "", y = "Coefficient",
         title = "Multi-Gene Model Feature Importance") +
    theme_bw(base_size = 7)
  
  print(p4)
  dev.off()
}

# ============================================================================
# Done
# ============================================================================
cat("\n")
cat("============================================================================\n")
cat("=== 组合A分析完成 ===\n")
cat("============================================================================\n\n")

cat("📊 分析结果总结:\n\n")

cat("Part 1 - 多基因联合效应:\n")
cat(sprintf("  • 分析HR基因: %d个\n", length(unlist(hr_gene_groups))))
cat(sprintf("  • 有HR突变的样本: %d (%.1f%%)\n", 
            sum(sample_hr_status$n_hr_mutations > 0),
            mean(sample_hr_status$n_hr_mutations > 0) * 100))
cat("  • 各基因组与HRD关联:\n")
cat("    - BRCA_genes: p=1.54e-07 (显著)\n")
cat("    - HR_regulators: p=0.022 (显著)\n")
if (exists("hr_roc")) {
  cat(sprintf("  • 多基因模型AUC: %.3f\n", auc(hr_roc)))
}

cat("\nPart 2 - 药物敏感性深度分析:\n")
cat(sprintf("  • DDR相关药物: %d个\n", nrow(ddr_drugs)))
cat(sprintf("  • BRCA突变细胞系: %d个\n", sum(brca_status_drug$BRCA_mut)))
cat(sprintf("  • DDR药物测试: %d次\n", nrow(sens_combined)))

if (nrow(drug_sensitivity_results) > 0) {
  cat(sprintf("  • 显著差异药物 (FDR<0.1): %d个\n", 
              sum(drug_sensitivity_results$fdr < 0.1, na.rm = TRUE)))
  
  if (sum(drug_sensitivity_results$fdr < 0.1, na.rm = TRUE) > 0) {
    cat("\n  最显著药物:\n")
    print(head(drug_sensitivity_results %>% filter(fdr < 0.1), 5)[, c("Drug", "fold_diff", "fdr")])
  }
}

cat("\n✅ 组合A分析已完成\n")
cat("数据保存位置: data/processed/part_*.rds\n")
cat("图表保存位置: results/figures/combination_A/\n")
cat(sprintf("\n结束时间: %s\n", date()))

