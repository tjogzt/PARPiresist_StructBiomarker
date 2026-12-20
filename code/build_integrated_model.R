#!/usr/bin/env R
# -------------------------------------------------------------------------
# Build the integrated prediction model.
# Combines stability, PPI, domain, and mutation-type features into a composite score.
# -------------------------------------------------------------------------

# cat("=== 构建整合预测模型 ===\n\n")

# suppressPackageStartupMessages({
# library(dplyr)
# })

# set.seed(49)

# Load all analysis results
# mutations <- readRDS("data/processed/mutations_deep_analysis.rds")
# ppi_results <- readRDS("data/processed/ppi_complex_analysis.rds")
# reversion_analysis <- readRDS("data/processed/reversion_mutation_analysis.rds")

# cat(sprintf("已加载%d个突变的分析结果\n\n", nrow(mutations)))

# ============================================
# Integrate the feature matrix
# ============================================
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  构建整合特征矩阵\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# features <- mutations %>%
# transmute(
# mutation_id = paste(gene, mutation, sep = "_"),
# gene = gene,
# domain = domain,
    
    # Stability features
# ddg = ddg_predicted,
# stability_impact_high = as.numeric(stability_impact == "High"),
    
    # PPI features
# ppi_score = ppi_score,
# ppi_critical = as.numeric(ppi_impact == "Critical"),
# ppi_high = as.numeric(ppi_impact %in% c("Critical", "High")),
    
    # Domain features
# domain_critical = as.numeric(domain %in% c("RING", "BRCT2", "DBD")),
    
    # Mutation type features
# is_cys = as.numeric(wt_aa == "C"),
# is_aromatic = as.numeric(wt_aa %in% c("W", "Y", "F")),
# to_proline = as.numeric(mut_aa == "P"),
# to_glycine = as.numeric(mut_aa == "G"),
    
    # Composite score
# pathogenicity_score = pathogenicity_score,
# pathogenicity_class = pathogenicity_class
# )

# cat("特征矩阵维度：\n")
# cat(sprintf("  样本数：%d\n", nrow(features)))
# cat(sprintf("  特征数：%d列\n", ncol(features)))

# ============================================
# Prediction model: PARPi sensitivity prediction
# ============================================
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  PARPi敏感性预测模型\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# Rules based on clinical evidence
# parpi_sensitivity_model <- features %>%
# mutate(
    # Predict PARPi sensitivity (illustrative only: not a real drug prediction)
    # Rules:
    # 1. High PPI impact -> high sensitivity (more severe HRD)
    # 2. High stability impact -> high sensitivity
    # 3. Mutation in a key domain -> high sensitivity
    
# predicted_sensitivity = (
# ppi_score * 0.40 +
# stability_impact_high * 2 +
# domain_critical * 1.5 +
# is_cys * 1.0 +
# pathogenicity_score * 0.30
# ) / 2.5,
    
# sensitivity_category = case_when(
# predicted_sensitivity >= 3 ~ "High sensitivity",
# predicted_sensitivity >= 2 ~ "Moderate sensitivity",
# predicted_sensitivity >= 1 ~ "Low sensitivity",
# TRUE ~ "Unknown"
# )
# )

# cat("PARPi敏感性预测分布：\n")
# print(table(parpi_sensitivity_model$sensitivity_category))

# Top predictions
# cat("\nTop 10高敏感性突变：\n")
# top_sensitive <- parpi_sensitivity_model %>%
# arrange(desc(predicted_sensitivity)) %>%
# head(10) %>%
# select(gene, mutation_id, domain, pathogenicity_score, predicted_sensitivity, sensitivity_category)
# print(top_sensitive)

# ============================================
# Reversion mutation risk assessment
# ============================================
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  回复突变风险评估模型\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# reversion_risk_model <- features %>%
# mutate(
    # Reversion mutation risk factors
    # 1. Truncating mutations (amenable to reversion)
    # 2. Frameshifts in non-critical regions (easy to restore via a second frameshift)
    # 3. Key domains retained
    
# reversion_potential = case_when(
# pathogenicity_class == "Likely Pathogenic" ~ {
        # Deleterious, but reversion is easy if function is not completely lost
# score <- ifelse(
# domain %in% c("Other"),
# 4,  # non-critical region, easy to restore
# ifelse(domain %in% c("OD"), 3,  # partly critical
# 2)  # critical domain, hard to restore but possible
# )
# score
# },
# pathogenicity_class == "VUS-Likely Deleterious" ~ 2,
# TRUE ~ 1
# ),
    
# reversion_mechanism_prediction = case_when(
# domain == "Other" & ppi_score < 3 ~ "Frameshift compensation",
# domain %in% c("BRCT2", "DBD") ~ "Secondary frameshift restoring reading frame",
# domain == "RING" ~ "Alternative translation initiation",
# domain == "Coiled-coil" ~ "Splice variant",
# TRUE ~ "Truncation-type reversion"
# )
# )

# cat("回复突变风险评估：\n")
# print(table(reversion_risk_model$reversion_potential))

# cat("\n回复机制预测分布：\n")
# print(table(reversion_risk_model$reversion_mechanism_prediction))

# ============================================
# VUS classification decision tree
# ============================================
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  VUS分类决策规则\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# vus_classification <- features %>%
# filter(grepl("VUS", pathogenicity_class)) %>%
# mutate(
    # Simplified ACMG-like rules
# pvs1 = domain_critical & (stability_impact_high | ppi_critical),  # Very strong
# ps1 = is_cys & ppi_high,  # Strong
# pm1 = domain_critical & !stability_impact_high,  # Moderate
# pp1 = ppi_high & !stability_impact_high,  # Supporting
    
# acmg_classification = case_when(
# pvs1 ~ "Likely Pathogenic (PVS1)",
# ps1 ~ "Likely Pathogenic (PS1)",
# pm1 ~ "VUS-Leaning Pathogenic (PM1)",
# pp1 ~ "VUS-Uncertain (PP1)",
# TRUE ~ "VUS-Leaning Benign"
# )
# )

# cat("VUS ACMG分类统计：\n")
# print(table(vus_classification$acmg_classification))

# ============================================
# Clinical decision support
# ============================================
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  临床决策支持系统\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# clinical_decision_support <- features %>%
# mutate(
    # Clinical recommendations
# parpi_recommendation = case_when(
# predicted_sensitivity >= 3 ~ "Strong candidate for PARPi therapy",
# predicted_sensitivity >= 2 ~ "PARPi therapy recommended with monitoring",
# predicted_sensitivity >= 1 ~ "Consider PARPi if HRD confirmed",
# TRUE ~ "Requires additional HRD testing"
# ),
    
# monitoring_recommendation = case_when(
# reversion_potential >= 3 ~ "Intensive ctDNA monitoring (every 6 weeks)",
# reversion_potential >= 2 ~ "Regular ctDNA monitoring (every 3 months)",
# TRUE ~ "Standard follow-up"
# ),
    
# resistance_risk = case_when(
# reversion_potential >= 3 ~ "High - 6-12 months resistance likely",
# reversion_potential >= 2 ~ "Intermediate - consider combination therapy",
# TRUE ~ "Low - good long-term response expected"
# )
# ) %>%
# select(mutation_id, gene, pathogenicity_class, parpi_recommendation, 
# monitoring_recommendation, resistance_risk)

# cat("临床建议示例（前10个）：\n")
# print(head(clinical_decision_support, 10))

# ============================================
# Save model results
# ============================================
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  保存整合模型结果\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# integrated_model <- list(
# features = features,
# parpi_sensitivity = parpi_sensitivity_model,
# reversion_risk = reversion_risk_model,
# vus_classification = vus_classification,
# clinical_support = clinical_decision_support,
  
# summary = list(
# total_mutations = nrow(features),
# high_sensitivity = sum(parpi_sensitivity_model$sensitivity_category == "High sensitivity"),
    
# high_reversion_risk = sum(reversion_risk_model$reversion_potential >= 3),
    
# vus_classified = sum(!is.na(vus_classification$acmg_classification))
# )
# )

# saveRDS(integrated_model, "data/processed/integrated_prediction_model.rds")
# write.csv(clinical_decision_support, 
# "data/processed/clinical_decision_support.csv",
# row.names = FALSE)

# cat("✓ 整合模型已保存\n\n")

# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("  整合模型构建完成！\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# cat("模型总结：\n")
# cat(sprintf("  总突变数：%d\n", integrated_model$summary$total_mutations))
# cat(sprintf("  高PARPi敏感性：%d个\n", integrated_model$summary$high_sensitivity))
# cat(sprintf("  高回复突变风险：%d个\n", integrated_model$summary$high_reversion_risk))
# cat(sprintf("  VUS已分类：%d个\n", integrated_model$summary$vus_classified))

# cat("\n下一步：生成最终报告和图表\n")

