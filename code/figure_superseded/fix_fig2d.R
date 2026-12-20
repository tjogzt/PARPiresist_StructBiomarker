## Fig2D v2: BLOSUM62 vs Predicted Probability — SIMPLIFIED
## Left: Pathogenic/Benign  Right: BRCA vs non-BRCA
## Equal width panels, legend at bottom
library(ggplot2); library(dplyr); library(xgboost); library(gridExtra)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4

.FULL_W  <- 180 / 25.4
.HALF_W  <- .FULL_W / 2
.BASE_FS <- 7
.CN_P <- "#C23531"; .CN_B <- "#3D6BA8"
.CN_GRAY <- "#5D6468"

set.seed(49)

# ── Load & predict ──────────────────────────────────────────────
pangene <- read.csv("data/processed/features_pangene.csv")
for (col in c("BLOSUM62","Grantham","Combined_score","Domain_importance",
              "In_functional_domain","Is_PPI_interface","Review_score","Label")) {
  pangene[[col]] <- as.numeric(pangene[[col]])
}
pangene <- pangene[complete.cases(pangene[, c("BLOSUM62","Grantham",
  "Combined_score","Domain_importance","Label")]), ]
pangene$Label_name <- ifelse(pangene$Label == 1, "Pathogenic", "Benign")

feature_cols <- c("BLOSUM62","Grantham","Combined_score","Domain_importance",
                   "In_functional_domain","Is_PPI_interface","Review_score")
X_all <- as.matrix(pangene[, feature_cols])
dt_all <- xgb.DMatrix(X_all, label = pangene$Label)
m_all <- xgb.train(list(objective = "binary:logistic", max_depth = 4, eta = 0.05,
  subsample = 0.8, colsample_bytree = 0.8, nthread = 2),
  dt_all, nrounds = 100, verbose = 0)
pangene$Pred_Prob <- predict(m_all, dt_all)

# ── Right panel grouping ────────────────────────────────────────
pangene$Group <- ifelse(pangene$Gene %in% c("BRCA1","BRCA2"), "BRCA", "non-BRCA")

# ── Shared theme ────────────────────────────────────────────────
.sci_theme <- theme_minimal(base_size = .BASE_FS) + theme(
  axis.text = element_text(size = .BASE_FS, color = "black"),
  axis.title = element_text(size = .BASE_FS),
  plot.title = element_text(size = .BASE_FS, face = "bold", hjust = 0.5),
  legend.position = "bottom",
  legend.text = element_text(size = .BASE_FS),
  legend.title = element_blank(),
  legend.key.size = unit(3, "mm"),
  plot.margin = margin(5, 5, 2, 5, unit = "pt"),
  panel.grid.major = element_line(linewidth = 0.2),
  panel.grid.minor = element_blank(),
  axis.line = element_line(linewidth = 0.3, color = "black"),
  axis.ticks = element_line(linewidth = 0.3, color = "black"))

# ── Left: Pathogenic vs Benign ──────────────────────────────────
p_left <- ggplot(pangene, aes(x = BLOSUM62, y = Pred_Prob, color = Label_name)) +
  geom_point(alpha = 0.35, size = 1.0) +
  scale_color_manual(values = c("Benign" = .CN_B, "Pathogenic" = .CN_P)) +
  geom_smooth(method = "loess", se = TRUE, color = .CN_GRAY, linewidth = 0.5, fill = "#E8E4DC") +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = .CN_P, linewidth = 0.3) +
  labs(x = "BLOSUM62 Score", y = "Predicted Probability",
       title = "By Classification") +
  .sci_theme

# ── Right: BRCA vs non-BRCA ─────────────────────────────────────
p_right <- ggplot(pangene, aes(x = BLOSUM62, y = Pred_Prob, color = Group)) +
  geom_point(alpha = 0.35, size = 1.0) +
  scale_color_manual(values = c("BRCA" = .CN_B, "non-BRCA" = .CN_P)) +
  geom_smooth(data = pangene[pangene$Group == "BRCA", ],
              method = "loess", se = TRUE, color = .CN_B, linewidth = 0.5, fill = alpha(.CN_B, 0.1)) +
  geom_smooth(data = pangene[pangene$Group == "non-BRCA", ],
              method = "loess", se = TRUE, color = .CN_P, linewidth = 0.5, fill = alpha(.CN_P, 0.1)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = .CN_GRAY, linewidth = 0.3) +
  labs(x = "BLOSUM62 Score", y = "", title = "BRCA vs Non-BRCA") +
  .sci_theme

# ── Save ────────────────────────────────────────────────────────
cairo_pdf(file.path(out_dir, "Fig2D_BLOSUM62_vs_Prob.pdf"),
          width = .FULL_W, height = mm2inch(75), family = "Arial")
grid.arrange(p_left, p_right, ncol = 2, widths = c(1, 1))
dev.off()

fi <- file.info(file.path(out_dir, "Fig2D_BLOSUM62_vs_Prob.pdf"))
cat(sprintf("Fig2D  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
