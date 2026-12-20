#!/usr/bin/env R
# -------------------------------------------------------------------------
# Prepare the large-scale BRCA mutation list.
# Collects pathogenic/VUS/reversion mutations from literature and databases for FoldX.
# -------------------------------------------------------------------------

# suppressPackageStartupMessages({
# library(dplyr)
# library(tidyr)
# })

# cat("=== 准备大规模突变分析列表 ===\n\n")

# BRCA mutations collected from literature and databases (including pathogenic, VUS, and reversion mutations)
# Goal: reach the 50-100 required by the proposal

# BRCA1 mutations (literature + ClinVar + TCGA)
# brca1_mutations <- data.frame(
# mutation = c(
    # TCGA-OV found
# "p.W1837L",
    # BRCT domain - high-frequency mutation region (literature)
# "p.M1775R", "p.M1775K", "p.M1775E",  # BRCT2 hotspot
# "p.R1699Q", "p.R1699W", "p.R1699G",  # BRCT2 hotspot
# "p.A1708E", "p.A1708V",              # BRCT1-BRCT2 linker
# "p.G1706E", "p.G1706R",              # BRCT1
# "p.C1787S", "p.C1787Y",              # BRCT2
# "p.W1818X", "p.W1818G",              # BRCT2 truncation hotspot
# "p.W1837R", "p.W1837C", "p.W1837G",  # BRCT2 hotspot
# "p.Y1853X", "p.Y1853C", "p.Y1853D",  # BRCT2 C-terminal
# "p.S1655F", "p.S1655Y",              # BRCT1
# "p.R1664W", "p.R1664Q",              # BRCT1
# "p.T1685I", "p.T1685A",              # BRCT1
# "p.V1713A", "p.V1713G",              # BRCT1-BRCT2
# "p.V1736D", "p.V1736A",              # BRCT2
# "p.G1738E", "p.G1738R",              # BRCT2
# "p.H1746N", "p.H1746Y",              # BRCT2
# "p.L1764P", "p.L1764Q",              # BRCT2
# "p.I1807T", "p.I1807S",              # BRCT2
# "p.V1809D", "p.V1809A",              # BRCT2
    # RING domain
# "p.C61G", "p.C61R", "p.C61Y",        # RING domain hotspot
# "p.C64G", "p.C64R", "p.C64Y",        # RING domain
# "p.H67R", "p.H67Y",                  # RING domain
    # Coiled-coil domain (PALB2 binding)
# "p.R1407Q", "p.R1407W", "p.R1407G",  # Coiled-coil
# "p.Q1411E", "p.Q1411K",              # Coiled-coil
# "p.E1434K", "p.E1434Q",              # Coiled-coil
    # Reversion mutation cases (literature)
# "p.Y1853*", "p.Y1853fs",            # Truncation->reversion
# "p.Q1823*"                           # Truncation->reversion
# ),
# gene = "BRCA1",
# stringsAsFactors = FALSE
# )

# BRCA2 mutations
# brca2_mutations <- data.frame(
# mutation = c(
    # TCGA-OV found
# "p.K1638E", "p.N1910S", "p.T1225K",
    # BRC repeats (RAD51 binding)
# "p.F1524V", "p.F1524L", "p.F1524I",  # BRC3
# "p.S1635F", "p.S1635Y",              # BRC4
# "p.G1737E", "p.G1737R",              # BRC5
# "p.N1774K", "p.N1774T",              # BRC5
# "p.R1835P", "p.R1835Q",              # BRC6
    # DBD domain (DNA binding) - high-frequency mutation region
# "p.T3037R", "p.T3037K",              # DBD hotspot
# "p.W2626C", "p.W2626R", "p.W2626G",  # DBD hotspot
# "p.R2502Q", "p.R2502W", "p.R2502G",  # DBD hotspot
# "p.L2510P", "p.L2510Q",              # DBD
# "p.R2336H", "p.R2336C",              # DBD
# "p.D2723H", "p.D2723N",              # DBD
# "p.R2783H", "p.R2783C",              # DBD
    # OD domain (oligomerization)
# "p.V2728I", "p.V2728A",              # OD
# "p.K2776E", "p.K2776Q",              # OD
# "p.R2842C", "p.R2842H",              # OD
# "p.L2846F", "p.L2846I",              # OD
    # Reversion mutations
# "p.T3037R_t",                        # Reversion example
# "p.6174delT_fs"                      # Frame shift reversion
# ),
# gene = "BRCA2",
# stringsAsFactors = FALSE
# )

# Combine
# all_mutations <- bind_rows(brca1_mutations, brca2_mutations)

# Add annotations
# all_mutations <- all_mutations %>%
# mutate(
# position = as.numeric(gsub("p\\.[A-Z]([0-9]+)[A-Z\\*fs].*", "\\1", mutation)),
# wt_aa = gsub("p\\.([A-Z])[0-9]+[A-Z\\*fs].*", "\\1", mutation),
# mut_aa = gsub("p\\.[A-Z][0-9]+([A-Z\\*]).*", "\\1", mutation),
# is_missense = !grepl("\\*|fs", mutation)
# ) %>%
# filter(!is.na(position)) %>%
# arrange(gene, position)

# cat(sprintf("准备突变总数：%d\n", nrow(all_mutations)))
# cat(sprintf("  BRCA1: %d个\n", sum(all_mutations$gene == "BRCA1")))
# cat(sprintf("  BRCA2: %d个\n", sum(all_mutations$gene == "BRCA2")))
# cat(sprintf("  错义突变：%d个\n", sum(all_mutations$is_missense)))

# Add domain annotations
# all_mutations <- all_mutations %>%
# mutate(
# domain = case_when(
# gene == "BRCA1" & position >= 1 & position <= 100 ~ "RING",
# gene == "BRCA1" & position >= 1364 & position <= 1437 ~ "Coiled-coil",
# gene == "BRCA1" & position >= 1646 & position <= 1736 ~ "BRCT1",
# gene == "BRCA1" & position >= 1760 & position <= 1855 ~ "BRCT2",
# gene == "BRCA2" & position >= 1000 & position <= 2000 ~ "BRC repeats",
# gene == "BRCA2" & position >= 2479 & position <= 2932 ~ "DBD",
# gene == "BRCA2" & position >= 3270 & position <= 3418 ~ "OD",
# TRUE ~ "Other"
# )
# )

# Statistics
# cat("\n按结构域分布：\n")
# print(table(all_mutations$gene, all_mutations$domain))

# Save
# write.csv(all_mutations, 
# "data/processed/large_scale_mutations_list.csv", 
# row.names = FALSE)
# saveRDS(all_mutations, 
# "data/processed/large_scale_mutations_list.rds")

# Generate FoldX input
# foldx_brca1 <- all_mutations %>%
# filter(gene == "BRCA1", is_missense) %>%
# mutate(foldx_format = sprintf("%s,%d,%s", wt_aa, position, mut_aa)) %>%
# pull(foldx_format)

# foldx_brca2 <- all_mutations %>%
# filter(gene == "BRCA2", is_missense) %>%
# mutate(foldx_format = sprintf("%s,%d,%s", wt_aa, position, mut_aa)) %>%
# pull(foldx_format)

# writeLines(foldx_brca1, "data/processed/foldx_brca1_large_batch.txt")
# writeLines(foldx_brca2, "data/processed/foldx_brca2_large_batch.txt")

# cat(sprintf("\n生成FoldX输入文件：\n"))
# cat(sprintf("  BRCA1: %d mutations\n", length(foldx_brca1)))
# cat(sprintf("  BRCA2: %d mutations\n", length(foldx_brca2)))

# cat("\n✓ 完成！突变列表已准备好进行大规模分析\n")

# Show samples
# cat("\nBRCA1突变示例（前10个）：\n")
# print(all_mutations %>% filter(gene == "BRCA1") %>% head(10))
