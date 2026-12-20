## Fig6C v2: BLOSUM62 vs Prob — tri-color by confidence level
library(ggplot2)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4

.HALF_W <- 85 / 25.4
.BASE_FS <- 7
.CN_P <- "#C23531"; .CN_B <- "#3D6BA8"; .CN_GRAY <- "#B5AFA0"

vus <- read.csv("results/vus_predictions_clean.csv")
vus$Category <- ifelse(vus$Pred_Prob > 0.8, "Pathogenic (>0.8)",
                ifelse(vus$Pred_Prob < 0.2, "Benign (<0.2)", "Uncertain (0.2–0.8)"))
vus$Category <- factor(vus$Category,
  levels = c("Pathogenic (>0.8)", "Uncertain (0.2–0.8)", "Benign (<0.2)"))

p <- ggplot(vus, aes(x = BLOSUM62, y = Pred_Prob, color = Category)) +
  geom_point(alpha = 0.35, size = 0.8) +
  scale_color_manual(values = c("Pathogenic (>0.8)" = .CN_P,
                                 "Uncertain (0.2–0.8)" = .CN_GRAY,
                                 "Benign (<0.2)" = .CN_B)) +
  geom_hline(yintercept = c(0.2, 0.5, 0.8),
             linetype = "dashed", color = c(.CN_B, "#8C8273", .CN_P),
             linewidth = 0.3) +
  geom_vline(xintercept = c(-2, -1, 0),
             linetype = "dotted", color = "#8C8273", linewidth = 0.2) +
  labs(x = "BLOSUM62 Score", y = "Predicted Probability",
       title = paste0("VUS: BLOSUM62 vs Prediction (n=",
                      format(nrow(vus), big.mark=","), ")")) +
  theme_minimal(base_size = .BASE_FS) +
  theme(
    axis.text = element_text(size = .BASE_FS, color = "black"),
    axis.title = element_text(size = .BASE_FS),
    plot.title = element_text(size = .BASE_FS, face = "bold", hjust = 0.5),
    legend.position = "bottom",
    legend.text = element_text(size = .BASE_FS),
    legend.title = element_blank(),
    legend.key.size = unit(3, "mm"),
    panel.grid.major = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5, 5, 5, 5, unit = "pt"),
    axis.line = element_line(linewidth = 0.3, color = "black"),
    axis.ticks = element_line(linewidth = 0.3, color = "black")
  ) +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 0.8)))

cairo_pdf(file.path(out_dir, "Fig6C_BLOSUM62_vs_Prob.pdf"),
          width = .HALF_W, height = mm2inch(68), family = "Arial")
print(p)
dev.off()

fi <- file.info(file.path(out_dir, "Fig6C_BLOSUM62_vs_Prob.pdf"))
cat(sprintf("Fig6C  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
