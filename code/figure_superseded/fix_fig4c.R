## Fig4C v2: Pan-Gene Feature Ranking — mean |d| across 10 genes
library(ggplot2)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4

.HALF_W <- 85 / 25.4 * 0.9
.BASE_FS <- 7

# ── Mean |Cohen d| across all genes ──────────────────────────────
df <- data.frame(
  Feature = c("Combined\nScore", "BLOSUM62", "Domain\nImportance",
              "Grantham", "FoldX \u0394\u0394G"),
  Mean_d = c(0.849, 0.845, 0.653, 0.633, 0.223),
  N_genes = c(8, 8, 6, 8, 1),
  Type = c("Evolutionary", "Evolutionary", "Structural", "Biochemical", "Physical"),
  stringsAsFactors = FALSE
)
df <- df[order(df$Mean_d, decreasing = TRUE), ]
df$Feature <- factor(df$Feature, levels = rev(df$Feature))

n <- nrow(df)
.cols <- colorRampPalette(c("#C23531", "#E8927A", "#7BA3CC", "#3D6BA8"))(n)

cat("Pan-gene feature ranking:\n")
for (i in 1:n) {
  cat(sprintf("  %-20s |d|=%.3f  (%d genes)\n",
    gsub("\n"," ",df$Feature[i]), df$Mean_d[i], df$N_genes[i]))
}

# ── Plot ────────────────────────────────────────────────────────
p <- ggplot(df, aes(x = Feature, y = Mean_d)) +
  geom_col(aes(fill = Feature), width = 0.65, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.3f", Mean_d), y = Mean_d + 0.03),
            size = .BASE_FS / .pt, fontface = "bold", hjust = 0) +
  geom_text(aes(label = paste0("n=", N_genes, " genes"), y = 0.02),
            size = .BASE_FS * 0.75 / .pt, hjust = 0, color = "gray50") +
  scale_fill_manual(values = .cols) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.2))) +
  geom_hline(yintercept = c(0.2, 0.5, 0.8), linetype = c("dotted","dashed","dotted"),
             color = c("#B5A050","#D4933F","#C23531"), linewidth = 0.4) +
  annotate("text", y = c(0.22, 0.52, 0.82), x = 0.55,
           label = c("Small","Medium","Large"), hjust = 0,
           size = .BASE_FS / .pt, color = c("#B5A050","#D4933F","#C23531")) +
  labs(x = "", y = "Mean |Cohen's d|",
       title = "Feature Ranking (Pan-Gene)") +
  coord_flip() +
  theme_minimal(base_size = .BASE_FS) +
  theme(
    axis.text = element_text(size = .BASE_FS, color = "black"),
    axis.title.x = element_text(size = .BASE_FS),
    plot.title = element_text(size = .BASE_FS, face = "bold", hjust = 0.5),
    legend.position = "none",
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5, 30, 2, 2, unit = "pt"),
    axis.line = element_line(linewidth = 0.3, color = "black"),
    axis.ticks = element_line(linewidth = 0.3, color = "black")
  )

cairo_pdf(file.path(out_dir, "Fig4C_Feature_Ranking.pdf"),
          width = .HALF_W, height = mm2inch(62), family = "Arial")
print(p)
dev.off()

fi <- file.info(file.path(out_dir, "Fig4C_Feature_Ranking.pdf"))
cat(sprintf("\nFig4C  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
