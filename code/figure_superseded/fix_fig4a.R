## Fig4A v3: Se/Sp Benchmark — ggrepel labels, clean layout
library(ggplot2)
library(ggrepel)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4

.HALF_W <- 85 / 25.4
.BASE_FS <- 7
.CN_P <- "#C23531"; .CN_B <- "#3D6BA8"; .CN_GRAY <- "#5D6468"

df <- data.frame(
  Predictor = c("BLOSUM62", "Grantham", "Combined\nScore", "Domain\nImportance",
                "FoldX \u0394\u0394G", "XGBoost\n(7 features)"),
  Se = c(0.71, 0.52, 0.56, 0.62, 0.65, 0.89),
  Sp = c(0.58, 0.51, 0.56, 0.86, 0.54, 0.59),
  Type = c("Single-feature", "Single-feature", "Single-feature", "Single-feature",
           "Single-feature", "Multi-feature"),
  stringsAsFactors = FALSE
)
df$Label <- gsub("\n", " ", df$Predictor)

.cols <- c(rep(.CN_B, 5), .CN_P)
.sizes <- c(rep(2.5, 5), 5)

p <- ggplot(df, aes(x = Sp, y = Se)) +
  geom_abline(slope = -1, intercept = 1, linetype = "dashed",
              color = .CN_GRAY, linewidth = 0.3) +
  geom_point(aes(color = Type, size = Type), alpha = 0.9) +
  scale_color_manual(values = c("Single-feature" = .CN_B, "Multi-feature" = .CN_P)) +
  scale_size_manual(values = c("Single-feature" = 3, "Multi-feature" = 5)) +
  geom_text_repel(aes(label = Label), size = .BASE_FS / .pt,
                  point.padding = 0.2, box.padding = 0.3,
                  min.segment.length = 0.05, segment.size = 0.3,
                  segment.color = "gray60", max.overlaps = 20,
                  show.legend = FALSE) +
  scale_x_continuous(limits = c(0.3, 1.05), expand = c(0, 0),
                     breaks = seq(0, 1, 0.2)) +
  scale_y_continuous(limits = c(0.3, 1.05), expand = c(0, 0),
                     breaks = seq(0, 1, 0.2)) +
  labs(x = "Specificity", y = "Sensitivity",
       title = "Predictor Benchmark (BRCA, n=644)") +
  theme_minimal(base_size = .BASE_FS) +
  theme(
    axis.text = element_text(size = .BASE_FS, color = "black"),
    axis.title = element_text(size = .BASE_FS),
    plot.title = element_text(size = .BASE_FS, face = "bold", hjust = 0.5),
    legend.position = "bottom",
    legend.text = element_text(size = .BASE_FS),
    legend.title = element_blank(),
    legend.key.size = unit(4, "mm"),
    panel.grid.major = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5, 5, 2, 2, unit = "pt"),
    axis.line = element_line(linewidth = 0.3, color = "black"),
    axis.ticks = element_line(linewidth = 0.3, color = "black")
  )

cairo_pdf(file.path(out_dir, "Fig4A_SeSp_Benchmark.pdf"),
          width = .HALF_W, height = mm2inch(68), family = "Arial")
print(p)
dev.off()

fi <- file.info(file.path(out_dir, "Fig4A_SeSp_Benchmark.pdf"))
cat(sprintf("Fig4A  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
