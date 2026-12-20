## Fig5: GDSC2 olaparib sensitivity — scarcity of BRCA-mutant cell lines
## Uses real truth table data/processed/gdsc2_brca_ic50.csv (542 lines: 8 truncating, 534 WT)
suppressMessages({library(ggplot2); library(data.table)})
set.seed(49)

d <- fread("data/processed/gdsc2_brca_ic50.csv")
d[, group := ifelse(trunc == TRUE, "BRCA truncating", "Wild-type")]
d[, group := factor(group, levels = c("BRCA truncating", "Wild-type"))]

## Unified usable-IC50 definition: finite, positive, and <=100 uM (same as gdsc2_analysis.R and S5).
## Excludes out-of-range values >100 uM (previously this figure used <=1000 uM, inconsistent with S5).
d[, ic50_plot := ifelse(is.finite(ic50) & ic50 > 0 & ic50 <= 100, ic50, NA_real_)]
d[, log10_ic50 := log10(ic50_plot)]

## ---- panel (a): box plot ----
mm <- 25.4
pa <- ggplot(d[!is.na(ic50_plot), ], aes(x = group, y = ic50_plot)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.3,
               fill = c("BRCA truncating" = "#C23531", "Wild-type" = "#3D6BA8")) +
  geom_jitter(width = 0.15, size = 0.5, alpha = 0.4) +
  annotate("text", x = 1, y = max(d$ic50_plot, na.rm = TRUE) * 0.95,
           label = "n = 4 usable IC50", size = 7 / .pt) +
  labs(x = NULL, y = "Olaparib IC50 (μM; usable ≤100 μM)") +
  theme_minimal(base_size = 7) +
  theme(legend.position = "none",
        axis.text = element_text(size = 7),
        axis.title = element_text(size = 7),
        panel.grid.minor = element_blank())

## ---- panel (b): usable IC50 count ----
## Emphasizes data scarcity (n=4 truncating) instead of a density curve over 4 points,
## which would over-read as a population distribution.
cnt <- d[!is.na(ic50_plot), .(n_usable = .N), by = group]
pb <- ggplot(cnt, aes(x = group, y = n_usable, fill = group)) +
  geom_col(width = 0.6, color = "grey30", linewidth = 0.3) +
  geom_text(aes(label = n_usable), vjust = -0.3, size = 8 / .pt) +
  scale_fill_manual(values = c("BRCA truncating" = "#C23531", "Wild-type" = "#3D6BA8")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Cell lines with usable IC50 (≤100 μM)") +
  theme_minimal(base_size = 8) +
  theme(legend.position = "none",
        axis.text = element_text(size = 8),
        axis.title = element_text(size = 8),
        plot.margin = margin(4, 4, 4, 4))

## combine side-by-side (equal width)
library(gridExtra)
out_dir <- "submission_preparation/my_manuscript/figures_final"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
cairo_pdf(file.path(out_dir, "Figure5_GDSC2_olaparib.pdf"),
          width = 180 / mm, height = 85 / mm, family = "Arial")
grid.arrange(pa, pb, ncol = 2, widths = c(1, 1))
dev.off()

cat("Fig5 saved: submission_preparation/my_manuscript/figures_final/Figure5_GDSC2_olaparib.pdf\n")
