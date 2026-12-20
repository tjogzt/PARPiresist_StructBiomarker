## Fig6A v2: VUS Prediction Distribution — tri-color, 0.2/0.5/0.8 thresholds
library(ggplot2)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4

.HALF_W <- 85 / 25.4
.BASE_FS <- 7
.CN_P <- "#C23531"; .CN_B <- "#3D6BA8"; .CN_GRAY <- "#B5AFA0"

vus <- read.csv("results/vus_predictions_clean.csv")

# Bin into 3 categories
vus$Category <- ifelse(vus$Pred_Prob > 0.8, "Pathogenic (>0.8)",
                ifelse(vus$Pred_Prob < 0.2, "Benign (<0.2)", "Uncertain (0.2–0.8)"))
vus$Category <- factor(vus$Category, levels = c("Pathogenic (>0.8)", "Uncertain (0.2–0.8)", "Benign (<0.2)"))

n_path <- sum(vus$Pred_Prob > 0.8)
n_unc  <- sum(vus$Pred_Prob >= 0.2 & vus$Pred_Prob <= 0.8)
n_ben  <- sum(vus$Pred_Prob < 0.2)

cat(sprintf("VUS: Pathogenic=%d, Uncertain=%d, Benign=%d, Total=%d\n",
  n_path, n_unc, n_ben, nrow(vus)))

p <- ggplot(vus, aes(x = Pred_Prob, fill = Category)) +
  geom_histogram(bins = 50, color = "white", linewidth = 0.15) +
  scale_fill_manual(values = c("Pathogenic (>0.8)" = .CN_P,
                                "Uncertain (0.2–0.8)" = .CN_GRAY,
                                "Benign (<0.2)" = .CN_B)) +
  geom_vline(xintercept = c(0.2, 0.5, 0.8),
             linetype = "dashed", color = c(.CN_B, "#8C8273", .CN_P),
             linewidth = 0.3) +
  annotate("text", x = 0.14, y = max(hist(vus$Pred_Prob, breaks=50, plot=FALSE)$counts) * 0.85,
           label = paste0("Benign\nn=", n_ben), size = .BASE_FS / .pt,
           color = .CN_B, hjust = 0.5, fontface = "bold") +
  annotate("text", x = 0.90, y = max(hist(vus$Pred_Prob, breaks=50, plot=FALSE)$counts) * 0.85,
           label = paste0("Pathogenic\nn=", n_path), size = .BASE_FS / .pt,
           color = .CN_P, hjust = 0.5, fontface = "bold") +
  annotate("text", x = 0.50, y = max(hist(vus$Pred_Prob, breaks=50, plot=FALSE)$counts) * 0.65,
           label = paste0("Uncertain\nn=", n_unc), size = .BASE_FS / .pt,
           color = "#8C8273", hjust = 0.5) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = "Predicted Pathogenicity Probability", y = "Number of VUS",
       title = paste0("VUS Prediction Distribution (n=", format(nrow(vus), big.mark=","), ")")) +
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
  )

cairo_pdf(file.path(out_dir, "Fig6A_VUS_Distribution.pdf"),
          width = .HALF_W, height = mm2inch(68), family = "Arial")
print(p)
dev.off()

fi <- file.info(file.path(out_dir, "Fig6A_VUS_Distribution.pdf"))
cat(sprintf("Fig6A  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
