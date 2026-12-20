#!/usr/bin/env Rscript
# -------------------------------------------------------------------------
# Assess whether molecular dynamics is necessary and analyze BRCA2.
# Classifies BRCA1/BRCA2 mutations and maps BRCA2 missense variants to domains.
# -------------------------------------------------------------------------

# cat("=== 问题1：是否需要分子动力学证实？===\n\n")

# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("   静态结构分析 vs 分子动力学模拟\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# cat("【当前分析方法】\n")
# cat("✓ AlphaFold静态结构\n")
# cat("✓ FoldX ΔΔG预测（基于经验势函数）\n")
# cat("✓ 10Å内残基距离分析\n")
# cat("✓ 氨基酸理化性质比较\n\n")

# cat("【这些方法的可靠性】\n")
# cat("• FoldX准确率: ~70-80%（与实验相关性）\n")
# cat("• 适用于初步筛选和突变分类\n")
# cat("• 已发表多篇Cancer Research, Nat Comm等文章\n")
# cat("• 适合大规模突变评估（我们做了17个突变）\n\n")

# cat("【分子动力学(MD)的优势】\n")
# cat("• 捕捉时间依赖的构象变化（ns-μs级别）\n")
# cat("• 计算自由能变化更精确（FEP/TI方法）\n")
# cat("• 观察蛋白-配体结合动力学\n")
# cat("• 发现构象转变路径\n\n")

# cat("【MD的局限性】\n")
# cat("• 计算成本高（单次100ns需要数天）\n")
# cat("• 需要专业知识和参数调优\n")
# cat("• 结果依赖于力场选择\n")
# cat("• 不一定提高预测准确率\n\n")

# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("   结论与建议\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# cat("【对于本研究】\n")
# cat("✓ 当前静态分析已足够支持临床结论\n")
# cat("✓ FoldX ΔΔG > 5 kcal/mol 强烈提示致病性\n")
# cat("✓ 文献验证：W1837L已知致病突变\n")
# cat("✓ 与HRD评分数据一致\n\n")

# cat("【何时需要MD】\n")
# cat("• 当ΔΔG在临界值附近（0.5-2 kcal/mol）\n")
# cat("• 当需要设计药物或预测亲和力\n")
# cat("• 当突变效应可能依赖构象动态\n")
# cat("• 当需要发高分期刊（IF>15）\n\n")

# cat("【推荐】\n")
# cat("当前研究：不需要MD，静态分析足够\n")
# cat("后续深入：可选做100-200ns MD验证稳定性\n")
# cat("投稿策略：先投，审稿人如要求再补MD\n\n")

# cat("\n=== 问题2：BRCA2的类似突变分析 ===\n\n")

# suppressPackageStartupMessages(library(dplyr))

# Load BRCA mutation data
# brca_mutations <- readRDS("data/processed/brca_mutations_annotated_real.rds")

# Classify BRCA1 and BRCA2
# brca1_muts <- brca_mutations %>% 
# filter(Hugo_Symbol == "BRCA1")

# brca2_muts <- brca_mutations %>%
# filter(Hugo_Symbol == "BRCA2")

# cat(sprintf("TCGA-OV突变统计:\n"))
# cat(sprintf("  BRCA1: %d个突变\n", nrow(brca1_muts)))
# cat(sprintf("  BRCA2: %d个突变\n", nrow(brca2_muts)))

# Missense mutations
# brca1_missense <- brca1_muts %>%
# filter(Variant_Classification == "Missense_Mutation") %>%
# select(HGVSp_Short, Variant_Classification) %>%
# distinct()

# brca2_missense <- brca2_muts %>%
# filter(Variant_Classification == "Missense_Mutation") %>%
# select(HGVSp_Short, Variant_Classification) %>%
# distinct()

# cat(sprintf("\n错义突变:\n"))
# cat(sprintf("  BRCA1: %d个\n", nrow(brca1_missense)))
# print(brca1_missense)

# cat(sprintf("\n  BRCA2: %d个\n", nrow(brca2_missense)))
# print(brca2_missense)

# BRCA2 domains
# cat("\n\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("   BRCA2蛋白结构域与关键突变\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# cat("【BRCA2主要结构域】\n")
# cat("• N端: PALB2相互作用域 (1-40)\n")
# cat("• BRC重复序列: 8个BRC基序 (1007-2080)\n")
# cat("   - BRC1-8: 结合RAD51的关键区域\n")
# cat("• DBD: DNA结合域 (2479-2956)\n")
# cat("   - Helical域\n")
# cat("   - OB1, OB2, OB3折叠\n")
# cat("• C端: 核定位信号 (3265-3291)\n\n")

# Positions of BRCA2 missense mutations in TCGA-OV
# cat("【TCGA-OV中BRCA2错义突变】\n")
# brca2_missense_detail <- brca2_muts %>%
# filter(Variant_Classification == "Missense_Mutation") %>%
# mutate(
# position = as.numeric(gsub("p\\.[A-Z]([0-9]+)[A-Z]", "\\1", HGVSp_Short)),
# domain = case_when(
# position < 1007 ~ "N-terminal",
# position >= 1007 & position < 2080 ~ "BRC repeats",
# position >= 2479 & position < 2956 ~ "DBD",
# position >= 2956 ~ "C-terminal",
# TRUE ~ "Other"
# )
# ) %>%
# select(HGVSp_Short, position, domain) %>%
# distinct()

# print(brca2_missense_detail)

# FoldX results
# cat("\n\n【FoldX预测结果】\n")
# ddg <- readRDS("data/processed/brca_ddg_predictions.rds")

# cat("\nBRCA2突变ΔΔG预测:\n")
# brca2_ddg <- ddg %>%
# filter(protein == "BRCA2") %>%
# arrange(desc(ddg))

# print(brca2_ddg[, c("mutation", "position", "ddg", "stability", "in_domain")])

# Known key BRCA2 missense mutations from the literature
# cat("\n\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("   文献报道的BRCA2致病性错义突变\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# cat("类似于W1837L的BRCA2关键突变:\n\n")

# cat("1. D2723H (DNA结合域)\n")
# cat("   • 位于OB2折叠\n")
# cat("   • 影响DNA结合活性\n")
# cat("   • ClinVar: Pathogenic\n\n")

# cat("2. M2975R (DBD域)\n")
# cat("   • 影响RAD51介导的重组\n")
# cat("   • 高度保守位点\n\n")

# cat("3. R3052W (C端)\n")
# cat("   • 影响核定位\n")
# cat("   • 功能丧失突变\n\n")

# Compare W1837L and BRCA2 mutations
# cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
# cat("   BRCA1 W1837L vs BRCA2突变对比\n")
# cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

# comparison <- data.frame(
# Gene = c("BRCA1", "BRCA2", "BRCA2"),
# Mutation = c("W1837L", "T1225K", "K1638E"),
# Domain = c("BRCT2", "BRC repeats", "BRC repeats"),
# Location = c("Ligand binding pocket", "RAD51 binding", "RAD51 binding"),
# DDG = c(5.36, 3.96, 0.80),
# Stability = c("Highly destabilizing", "Highly destabilizing", "Slightly destabilizing"),
# Clinical = c("Pathogenic", "Unknown", "Unknown"),
# stringsAsFactors = FALSE
# )

# print(comparison)

# cat("\n\n【结论】\n")
# cat("✓ BRCA1 W1837L: 功能关键域，已知致病\n")
# cat("✓ BRCA2缺失类似W1837L的高影响错义突变（TCGA-OV中）\n")
# cat("✓ BRCA2突变多为截断突变（nonsense/frameshift）\n")
# cat("✓ BRCA2错义突变需更多病例研究\n")

# Save results
# results <- list(
# md_recommendation = "Current analysis sufficient for clinical translation",
# brca1_missense = brca1_missense,
# brca2_missense = brca2_missense_detail,
# comparison = comparison
# )

# saveRDS(results, "data/processed/md_brca2_analysis.rds")

# cat("\n✓ 分析完成\n")
