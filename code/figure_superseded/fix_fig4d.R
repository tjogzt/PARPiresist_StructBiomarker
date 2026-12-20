## Fig4D v2: Accuracy Barplot — ggplot, extended predictors
library(ggplot2)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4

.HALF_W <- 85 / 25.4 * 0.9
.BASE_FS <- 7

# ── Data (from benchmark_predictors.csv + computed) ─────────────
df <- data.frame(
  Predictor = c("BLOSUM62", "Grantham", "Combined\nScore", "Domain\nImportance",
                "FoldX \u0394\u0394G", "XGBoost\n(7 features)"),
  Accuracy  = c(0.638, 0.515, 0.560, 0.740, 0.585, 0.730),
  Type = c("Single", "Single", "Single", "Single", "Single", "Multi"),
  stringsAsFactors = FALSE
)
df <- df[order(df$Accuracy, decreasing = TRUE), ]
df$Predictor <- factor(df$Predictor, levels = rev(df$Predictor))

n <- nrow(df)
.cols <- c(colorRampPalette(c("#3D6BA8", "#7BA3CC"))(sum(df$Type=="Single")), "#C23531")

p <- ggplot(df, aes(x = Predictor, y = Accuracy)) +
  geom_col(aes(fill = Predictor), width = 0.65, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.3f", Accuracy), y = Accuracy + 0.02),
            size = .BASE_FS / .pt, fontface = "bold", hjust = 0) +
  scale_fill_manual(values = .cols) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.2)), limits = c(0, 0.95)) +
  geom_hline(yintercept = 0.5, linetype = "dotted", color = "#B5A050", linewidth = 0.4) +
  annotate("text", y = 0.51, x = 0.55, label = "Random", hjust = 0,
           size = .BASE_FS / .pt, color = "#B5A050") +
  labs(x = "", y = "Accuracy",
       title = "Predictor Accuracy (BRCA)") +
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

cairo_pdf(file.path(out_dir, "Fig4D_Accuracy_Barplot.pdf"),
          width = .HALF_W, height = mm2inch(62), family = "Arial")
print(p)
dev.off()

fi <- file.info(file.path(out_dir, "Fig4D_Accuracy_Barplot.pdf"))
cat(sprintf("Fig4D  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
