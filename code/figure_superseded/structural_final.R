# -------------------------------------------------------------------------
# Structural biology analysis.
# Loads structural data, defines domains, and generates domain/hotspot figures.
# -------------------------------------------------------------------------

# library(data.table)
# library(dplyr)
# library(ggplot2)

# cat("=== 结构生物学分析 ===\n\n")

# Load data
# brca <- readRDS("data/processed/final_clinical_results.rds")$brca_annotated
# brca <- brca %>%
# mutate(
# aa_ref = gsub("p\\.([A-Z])[0-9]+.*", "\\1", Amino_Acid_Change),
# aa_pos = as.numeric(gsub("p\\.[A-Z]([0-9]+).*", "\\1", Amino_Acid_Change)),
# aa_mut = gsub(".*[0-9]+([A-Z*]+).*", "\\1", Amino_Acid_Change)
# ) %>%
# filter(!is.na(aa_pos))

# Domain definitions
# brca1_domains <- data.frame(
# domain = c("RING", "BRCT"),
# start = c(1, 1642),
# end = c(110, 1863),
# gene = "BRCA1"
# )

# brca2_domains <- data.frame(
# domain = c("BRC", "DBD", "Tower"),
# start = c(1000, 2450, 3050),
# end = c(2200, 2700, 3200),
# gene = "BRCA2"
# )

# Mapping
# brca$domain <- "Other"
# for (i in 1:nrow(brca1_domains)) {
# idx <- brca$gene == "BRCA1" & brca$aa_pos >= brca1_domains$start[i] & brca$aa_pos <= brca1_domains$end[i]
# brca$domain[idx] <- as.character(brca1_domains$domain[i])
# }
# for (i in 1:nrow(brca2_domains)) {
# idx <- brca$gene == "BRCA2" & brca$aa_pos >= brca2_domains$start[i] & brca$aa_pos <= brca2_domains$end[i]
# brca$domain[idx] <- as.character(brca2_domains$domain[i])
# }

# Statistics
# domain_stats <- brca %>%
# group_by(gene, domain) %>%
# summarise(n = n(), .groups = "drop") %>%
# arrange(gene, desc(n))

# cat("结构域突变分布:\n")
# print(domain_stats)

# Hotspots
# hotspots <- brca %>%
# group_by(gene, aa_pos, aa_ref, aa_mut) %>%
# summarise(n = n(), domain = first(domain), clinical = first(clinical_class), .groups = "drop") %>%
# arrange(desc(n)) %>%
# head(15)

# cat("\n热点突变:\n")
# print(hotspots)

# Figures
# dir.create("results/figures/structural_analysis", showWarnings = FALSE)

# cairo_pdf("results/figures/structural_analysis/fig_brca1_domain.pdf",
# width = 140/25.4, height = 70/25.4, family = "Helvetica")

# p1 <- brca %>%
# filter(gene == "BRCA1") %>%
# ggplot(aes(x = aa_pos)) +
# geom_rect(data = brca1_domains, aes(xmin = start, xmax = end, 
# ymin = -Inf, ymax = Inf, fill = domain),
# alpha = 0.2, inherit.aes = FALSE) +
# geom_histogram(bins = 50, fill = "#E41A1C", alpha = 0.7) +
# scale_fill_brewer(palette = "Set2") +
# labs(x = "Amino Acid Position", y = "Mutations",
# title = "BRCA1: Mutations Across Functional Domains") +
# theme_bw(base_size = 7)

# print(p1)
# dev.off()

# cairo_pdf("results/figures/structural_analysis/fig_brca2_domain.pdf",
# width = 140/25.4, height = 70/25.4, family = "Helvetica")

# p2 <- brca %>%
# filter(gene == "BRCA2") %>%
# ggplot(aes(x = aa_pos)) +
# geom_rect(data = brca2_domains, aes(xmin = start, xmax = end,
# ymin = -Inf, ymax = Inf, fill = domain),
# alpha = 0.2, inherit.aes = FALSE) +
# geom_histogram(bins = 50, fill = "#377EB8", alpha = 0.7) +
# scale_fill_brewer(palette = "Set2") +
# labs(x = "Amino Acid Position", y = "Mutations",
# title = "BRCA2: Mutations Across Functional Domains") +
# theme_bw(base_size = 7)

# print(p2)
# dev.off()

# Save
# saveRDS(list(brca = brca, hotspots = hotspots, stats = domain_stats),
# "data/processed/structural_analysis_complete.rds")

# cat("\n✅ 结构分析完成！\n")
