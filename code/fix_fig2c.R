## Fig2C v2: Cohen's d Barplot — FIXED
## Changes: (1) ggplot (2) includes FoldX ΔΔG (3) manuscript-consistent d values
## (4) Chinese palette gradient (5) sorted descending
library(ggplot2)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4

.HALF_W  <- 85 / 25.4
.BASE_FS <- 7

# ── Manuscript-consistent Cohen's d values ──────────────────────
# From Table_Effect_Sizes.csv + model_comparison.csv
# NOTE: FoldX ΔΔG (d=0.430) was RETRACTED -- it came from the property-based
# surrogate model and is not a fair comparison (only 11/172 variants computable).
# Authoritative effect sizes: results/Table_Effect_Sizes.csv.
eff_df <- data.frame(
  Feature = c("BLOSUM62", "Combined\nScore", "Domain\nImportance",
              "Grantham"),
  Cohens_d = c(0.724, 0.730, 0.675, 0.575),
  Type = c("Evolutionary", "Combined", "Structural", "Biochemical"),
  stringsAsFactors = FALSE
)
eff_df <- eff_df[order(eff_df$Cohens_d, decreasing = TRUE), ]
eff_df$Feature <- factor(eff_df$Feature, levels = eff_df$Feature)

# ── Color: gradient from vermilion (top/strong) to azurite (bottom/weak) ─
n <- nrow(eff_df)
.cols <- colorRampPalette(c("#C23531", "#E8927A", "#7BA3CC", "#3D6BA8"))(n)

cat("Features by Cohen's d:\n")
for (i in 1:n) {
  cat(sprintf("  %-20s d=%.2f  %s\n", gsub("\n"," ",eff_df$Feature[i]),
    eff_df$Cohens_d[i], eff_df$Type[i]))
}

# ── Plot ────────────────────────────────────────────────────────
p <- ggplot(eff_df, aes(x = Feature, y = Cohens_d, fill = Feature)) +
  geom_col(width = 0.65, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.2f", Cohens_d), y = Cohens_d + 0.04),
            size = .BASE_FS / .pt, fontface = "bold", vjust = 0) +
  scale_fill_manual(values = .cols) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18)),
                     limits = c(0, max(eff_df$Cohens_d) * 1.22)) +
  geom_hline(yintercept = 0.2, linetype = "dotted", color = "#B5A050", linewidth = 0.4) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "#D4933F", linewidth = 0.4) +
  geom_hline(yintercept = 0.8, linetype = "dotted", color = "#C23531", linewidth = 0.4) +
  annotate("text", x = 0.55, y = 0.23, label = "Small", hjust = 0,
           size = .BASE_FS * 0.55 / .pt, color = "#B5A050") +
  annotate("text", x = 0.55, y = 0.53, label = "Medium", hjust = 0,
           size = .BASE_FS * 0.55 / .pt, color = "#D4933F") +
  annotate("text", x = 0.55, y = 0.83, label = "Large", hjust = 0,
           size = .BASE_FS * 0.55 / .pt, color = "#C23531") +
  labs(x = "", y = "Cohen's d",
       title = "Single-Feature Effect Sizes (BRCA)") +
  theme_minimal(base_size = .BASE_FS) +
  theme(
    axis.text.x = element_text(size = .BASE_FS, color = "black"),
    axis.text.y = element_text(size = .BASE_FS),
    axis.title.y = element_text(size = .BASE_FS),
    plot.title = element_text(size = .BASE_FS + 1, face = "bold", hjust = 0.5),
    legend.position = "none",
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5, 8, 2, 2, unit = "pt"),
    axis.line = element_line(linewidth = 0.3, color = "black"),
    axis.ticks = element_line(linewidth = 0.3, color = "black")
  )

cairo_pdf(file.path(out_dir, "Fig2C_CohensD_Barplot.pdf"),
          width = .HALF_W, height = mm2inch(65), family = "Arial")
print(p)
dev.off()

fi <- file.info(file.path(out_dir, "Fig2C_CohensD_Barplot.pdf"))
cat(sprintf("\nFig2C  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
