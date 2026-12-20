## Fig3B v2: Feature Importance — ggplot, clean
## BRCA-only XGBoost gain values, Chinese palette gradient
library(ggplot2)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4

.FULL_W  <- 180 / 25.4
.BASE_FS <- 7

# ── Feature importance data (BRCA-only XGBoost) ─────────────────
imp <- read.csv("results/feature_importance_xgboost.csv")
imp$Feature_label <- c(
  "Domain_importance"    = "Domain Importance",
  "Combined_score"       = "Combined Score",
  "Grantham"             = "Grantham Distance",
  "BLOSUM62"             = "BLOSUM62 Score",
  "Review_score"         = "Review Confidence",
  "Is_PPI_interface"     = "PPI Interface",
  "In_functional_domain" = "In Functional Domain"
)[imp$Feature]

# Sort descending
imp <- imp[order(imp$Gain, decreasing = TRUE), ]
imp$Feature_label <- factor(imp$Feature_label, levels = rev(imp$Feature_label))

# Group: structural vs evolutionary
imp$Type <- ifelse(imp$Feature %in% c("BLOSUM62","Grantham","Combined_score"),
                    "Evolutionary", "Structural")

n <- nrow(imp)
.cols <- colorRampPalette(c("#C23531", "#E8927A", "#7BA3CC", "#3D6BA8"))(n)

cat("Feature importance (BRCA):\n")
for (i in 1:n) {
  cat(sprintf("  %-25s Gain=%.1f%%\n", 
    as.character(imp$Feature_label[i]), imp$Gain[i] * 100))
}

# ── Plot ────────────────────────────────────────────────────────
p <- ggplot(imp, aes(x = Gain * 100, y = Feature_label)) +
  geom_col(aes(fill = Feature_label), width = 0.7, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.1f%%", Gain * 100), 
                x = Gain * 100 + max(Gain) * 3),
            size = .BASE_FS / .pt, hjust = 0) +
  scale_fill_manual(values = .cols) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = "Gain (%)", y = "",
       title = "XGBoost Feature Importance (BRCA, n=644)") +
  theme_minimal(base_size = .BASE_FS) +
  theme(
    axis.text = element_text(size = .BASE_FS, color = "black"),
    axis.title.x = element_text(size = .BASE_FS),
    plot.title = element_text(size = .BASE_FS + 1, face = "bold", hjust = 0.5),
    legend.position = "none",
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5, 40, 2, 2, unit = "pt"),
    axis.line = element_line(linewidth = 0.3, color = "black"),
    axis.ticks = element_line(linewidth = 0.3, color = "black")
  )

cairo_pdf(file.path(out_dir, "Fig3B_Feature_Importance.pdf"),
          width = .FULL_W, height = mm2inch(70), family = "Arial")
print(p)
dev.off()

fi <- file.info(file.path(out_dir, "Fig3B_Feature_Importance.pdf"))
cat(sprintf("\nFig3B  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
