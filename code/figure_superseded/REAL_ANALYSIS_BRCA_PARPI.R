#!/usr/bin/env Rscript
# 
# Real data analysis: FoldX ΔΔG + cell-line PARPi sensitivity
#

library(dplyr)
library(ggplot2)

cat("=== 真实数据分析 ===\n\n")

# 1. Read the real FoldX results
foldx <- read.csv('structural_biomarker/foldx/precise_ddG_results.csv')
cat("FoldX结果: n =", nrow(foldx), "\n")

# 2. Read cell-line data (units confirmed as nM)
cells <- read.csv('data/processed/brca_cell_line_drug_data.csv')
cat("细胞系数据: n =", nrow(cells), "\n")

# 3. Statistical analysis
cat("\n=== Olaparib IC50统计 (单位: nM) ===\n")
brca_mut <- cells %>% filter(brca_group == "BRCA mutated")
wt <- cells %>% filter(brca_group == "Wild-type")

cat(sprintf("BRCA mutant: 中位数=%.1f nM (%.4f μM), n=%d\n", 
            median(brca_mut$olaparib_ic50), 
            median(brca_mut$olaparib_ic50)/1000, 
            nrow(brca_mut)))
cat(sprintf("Wild-type: 中位数=%.1f nM (%.4f μM), n=%d\n", 
            median(wt$olaparib_ic50), 
            median(wt$olaparib_ic50)/1000, 
            nrow(wt)))

# Wilcoxon test
wilcox <- wilcox.test(brca_mut$olaparib_ic50, wt$olaparib_ic50)
cat(sprintf("\nWilcoxon p-value: %.4e\n", wilcox$p.value))

# Effect size
d <- (median(wt$olaparib_ic50) - median(brca_mut$olaparib_ic50)) / 
     sqrt((sd(brca_mut$olaparib_ic50)^2 + sd(wt$olaparib_ic50)^2)/2)
cat(sprintf("Cohen's d: %.2f\n", d))

# 4. FoldX result statistics
cat("\n=== FoldX ΔΔG统计 ===\n")
cat(sprintf("Pathogenic: 中位数=%.2f kcal/mol, n=%d\n", 
            median(foldx$DDG_Precise[foldx$Original_Class=="Pathogenic"]),
            sum(foldx$Original_Class=="Pathogenic")))
cat(sprintf("Benign: 中位数=%.2f kcal/mol, n=%d\n", 
            median(foldx$DDG_Precise[foldx$Original_Class=="Benign"]),
            sum(foldx$Original_Class=="Benign")))
cat(sprintf("VUS: 中位数=%.2f kcal/mol, n=%d\n", 
            median(foldx$DDG_Precise[foldx$Original_Class=="VUS"]),
            sum(foldx$Original_Class=="VUS")))

# 5. Save results
results <- list(
  drug_sensitivity = list(
    brca_mut_median_nm = median(brca_mut$olaparib_ic50),
    wt_median_nm = median(wt$olaparib_ic50),
    p_value = wilcox$p.value,
    cohens_d = d
  ),
  foldx = list(
    pathogenic_median = median(foldx$DDG_Precise[foldx$Original_Class=="Pathogenic"]),
    benign_median = median(foldx$DDG_Precise[foldx$Original_Class=="Benign"]),
    vus_median = median(foldx$DDG_Precise[foldx$Original_Class=="VUS"]),
    n_destabilizing = sum(foldx$DDG_Precise > 2),
    proportion_destabilizing = mean(foldx$DDG_Precise > 2)
  )
)

saveRDS(results, 'data/processed/real_analysis_results.rds')
cat("\n结果已保存到: data/processed/real_analysis_results.rds\n")

# 6. Generate figures
pdf('results/figures/real_analysis_summary.pdf', width=8, height=6)
par(mfrow=c(2,2))

# Figure 1: IC50 comparison
boxplot(brca_mut$olaparib_ic50/1000, wt$olaparib_ic50/1000,
        names=c("BRCA mutant", "Wild-type"),
        main="Olaparib IC50",
        ylab="IC50 (μM)",
        col=c("#E41A1C", "#377EB8"))

# Figure 2: FoldX ΔΔG distribution
boxplot(DDG_Precise ~ Original_Class, data=foldx,
        main="FoldX ΔΔG by Clinical Classification",
        ylab="ΔΔG (kcal/mol)",
        col=c("#4DAF4A", "#FF7F00", "#984EA3", "#FFFF33"))

# Figure 3: Domain ΔΔG
domain_med <- foldx %>% 
  group_by(Domain) %>% 
  summarise(median_ddg = median(DDG_Precise), n=n())
barplot(domain_med$median_ddg, names.arg=domain_med$Domain,
        main="Median ΔΔG by Domain",
        ylab="ΔΔG (kcal/mol)",
        col="steelblue")

# Figure 4: Fraction of destabilizing mutations
destab_prop <- foldx %>% 
  group_by(Domain) %>% 
  summarise(prop = mean(DDG_Precise > 2) * 100)
barplot(destab_prop$prop, names.arg=destab_prop$Domain,
        main="% Highly Destabilizing (ΔΔG>2)",
        ylab="Percentage",
        col="coral")

dev.off()
cat("图表已保存到: results/figures/real_analysis_summary.pdf\n")
