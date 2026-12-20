#!/usr/bin/env Rscript
# -------------------------------------------------------------------------
# Short-term extension: mutation analysis of HRD pathway genes.
# Filters HRD gene mutations and computes a pathway-level score.
# -------------------------------------------------------------------------

# cat("=== 短期扩展分析：其他HRD基因分析 ===\n\n")

# suppressPackageStartupMessages({
# library(dplyr)
# library(ggplot2)
# library(tidyr)
# })

# Load mutation data
# if (file.exists("data/raw/somatic_mutations/TCGA-OV.somatic.maf.gz")) {
# mutations <- read.table(gzfile("data/raw/somatic_mutations/TCGA-OV.somatic.maf.gz"),
# header = TRUE, sep = "\t", quote = "", 
# stringsAsFactors = FALSE, comment.char = "#")
  
  # HRD pathway genes
# hrd_genes <- c("BRCA1", "BRCA2", "PALB2", "ATM", "CHEK2", 
# "RAD51C", "RAD51D", "BARD1", "BRIP1", "FANCM")
  
  # Filter mutations in HRD genes
# hrd_mutations <- mutations %>%
# filter(Hugo_Symbol %in% hrd_genes) %>%
# filter(Variant_Classification %in% c("Missense_Mutation", "Nonsense_Mutation",
# "Frame_Shift_Del", "Frame_Shift_Ins",
# "Splice_Site")) %>%
# select(Hugo_Symbol, Tumor_Sample_Barcode, Variant_Classification, HGVSp_Short)
  
# cat(sprintf("找到HRD基因突变: %d个\n", nrow(hrd_mutations)))
  
  # Count by gene
# gene_summary <- hrd_mutations %>%
# group_by(Hugo_Symbol) %>%
# summarise(
# n_mutations = n(),
# n_patients = n_distinct(Tumor_Sample_Barcode),
# truncating = sum(Variant_Classification %in% c("Nonsense_Mutation", 
# "Frame_Shift_Del", "Frame_Shift_Ins")),
# missense = sum(Variant_Classification == "Missense_Mutation"),
# splice = sum(Variant_Classification == "Splice_Site")
# ) %>%
# arrange(desc(n_patients))
  
# cat("\nHRD基因突变统计:\n")
# print(gene_summary)
  
  # Plotting
# plot_data <- gene_summary %>%
# pivot_longer(cols = c(truncating, missense, splice),
# names_to = "type", values_to = "count") %>%
# mutate(
# type = factor(type, levels = c("truncating", "missense", "splice"),
# labels = c("Truncating", "Missense", "Splice"))
# )
  
# cairo_pdf("results/figures/fig_hrd_pathway_genes.pdf",
# width = 100/25.4, height = 70/25.4)
  
# p <- ggplot(plot_data, aes(x = reorder(Hugo_Symbol, -n_patients), 
# y = count, fill = type)) +
# geom_bar(stat = "identity", alpha = 0.8) +
# scale_fill_brewer(palette = "Set2") +
# labs(x = "Gene", y = "Number of Mutations", fill = "Type") +
# theme_classic(base_size = 7) +
# theme(legend.position = c(0.85, 0.75),
# legend.background = element_blank(),
# axis.text.x = element_text(angle = 45, hjust = 1))
  
# print(p)
# dev.off()
  
# cat("\n✓ HRD基因突变图表已保存\n")
  
  # Compute HRD pathway score
# hrd_gene_freq <- gene_summary$n_patients / 407  # total number of samples
# hrd_pathway_score <- sum(hrd_gene_freq)
  
# cat(sprintf("\nHRD通路基因总突变频率: %.1f%%\n", hrd_pathway_score * 100))
  
  # Save results
# saveRDS(gene_summary, "data/processed/hrd_pathway_genes_summary.rds")
# }

# cat("\n✓ 分析完成\n")
