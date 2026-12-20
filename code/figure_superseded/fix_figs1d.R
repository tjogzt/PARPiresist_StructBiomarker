## FigS1D v2: Sample Size vs AUC — real 5-fold CV data only
library(ggplot2)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4

.HALF_W <- 85 / 25.4
.BASE_FS <- 7
.CN_P <- "#C23531"; .CN_B <- "#3D6BA8"; .CN_GRAY <- "#B5AFA0"

df <- data.frame(
  Gene = c("BRCA1","BRCA2","ATM",
           "BRCA1/2","All 10"),
  N    = c(343, 301, 202,
           644, 986),
  AUC  = c(0.893, 0.724, 0.819,
           0.836, 0.801),
  SD   = c(0.044, 0.059, 0.185,
           NA, NA),
  Model = c("Per-gene","Per-gene","Per-gene",
            "Pooled","Pooled"),
  stringsAsFactors = FALSE
)
df$Model <- factor(df$Model, levels = c("Per-gene","Pooled"))

cat("Real CV data:\n")
for (i in 1:nrow(df)) {
  cat(sprintf("  %-12s N=%-4d AUC=%.3f", df$Gene[i], df$N[i], df$AUC[i]))
  if (!is.na(df$SD[i])) cat(sprintf(" ± %.3f", df$SD[i]))
  cat(sprintf("  [%s]\n", df$Model[i]))
}

p <- ggplot(df, aes(x = N, y = AUC)) +
  geom_smooth(method = "lm", se = TRUE, color = .CN_GRAY,
              linewidth = 0.5, alpha = 0.15, fullrange = FALSE) +
  geom_point(aes(color = Model, shape = Model), size = 3, alpha = 0.9) +
  geom_errorbar(data = df[!is.na(df$SD), ],
                aes(ymin = AUC - SD, ymax = AUC + SD),
                width = 10, linewidth = 0.3, color = .CN_GRAY) +
  geom_text(aes(label = Gene), vjust = -1.3, size = .BASE_FS * 0.75 / .pt,
            show.legend = FALSE) +
  scale_color_manual(values = c("Per-gene" = .CN_P, "Pooled" = .CN_B)) +
  scale_shape_manual(values = c("Per-gene" = 16, "Pooled" = 17)) +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.08))) +
  scale_y_continuous(limits = c(0.65, 0.98), expand = c(0, 0)) +
  labs(x = "Sample Size (n)", y = "AUC (5-fold CV)",
       title = "Sample Size vs Model Performance",
       caption = "Per-gene: single-gene XGBoost | Pooled: mixed-gene models") +
  theme_minimal(base_size = .BASE_FS) +
  theme(
    axis.text = element_text(size = .BASE_FS, color = "black"),
    axis.title = element_text(size = .BASE_FS),
    plot.title = element_text(size = .BASE_FS, face = "bold", hjust = 0.5),
    plot.caption = element_text(size = .BASE_FS * 0.8, hjust = 0.5, color = "gray40"),
    legend.position = "bottom",
    legend.text = element_text(size = .BASE_FS),
    legend.title = element_blank(),
    panel.grid.major = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5, 5, 5, 5, unit = "pt"),
    axis.line = element_line(linewidth = 0.3, color = "black"),
    axis.ticks = element_line(linewidth = 0.3, color = "black")
  )

cairo_pdf(file.path(out_dir, "FigS1B_SampleSize_vs_AUC.pdf"),
          width = .HALF_W, height = mm2inch(68), family = "Arial")
print(p)
dev.off()

fi <- file.info(file.path(out_dir, "FigS1B_SampleSize_vs_AUC.pdf"))
cat(sprintf("\nFigS1B  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
