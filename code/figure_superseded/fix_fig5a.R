## Fig5A v2: Pan-Gene Feature Importance — single all-gene XGBoost model
library(ggplot2); library(xgboost)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4

.FULL_W  <- 180 / 25.4
.BASE_FS <- 7

# ── Train pan-gene XGBoost ──────────────────────────────────────
pangene <- read.csv("data/processed/features_pangene.csv")
for(col in c("BLOSUM62","Grantham","Combined_score","Domain_importance",
  "In_functional_domain","Is_PPI_interface","Review_score","Label")) {
  pangene[[col]] <- as.numeric(pangene[[col]])
}
pangene <- pangene[complete.cases(pangene[, c("BLOSUM62","Grantham",
  "Combined_score","Domain_importance","Label")]), ]

feature_cols <- c("BLOSUM62","Grantham","Combined_score","Domain_importance",
                   "In_functional_domain","Is_PPI_interface","Review_score")
X_all <- as.matrix(pangene[, feature_cols])
set.seed(49)
dt_all <- xgb.DMatrix(X_all, label = pangene$Label)
m_all <- xgb.train(list(objective="binary:logistic", max_depth=4, eta=0.05,
  subsample=0.8, colsample_bytree=0.8, nthread=2),
  dt_all, nrounds=100, verbose=0)
imp <- xgb.importance(feature_names=feature_cols, model=m_all)

# ── Feature labels ──────────────────────────────────────────────
fl <- c("Combined_score"="Combined Score", "Grantham"="Grantham Distance",
  "Domain_importance"="Domain Importance", "In_functional_domain"="In Functional Domain",
  "BLOSUM62"="BLOSUM62 Score", "Review_score"="Review Confidence",
  "Is_PPI_interface"="PPI Interface")
imp$Flab <- fl[imp$Feature]
imp$Flab <- factor(imp$Flab, levels = rev(imp$Flab))

n <- nrow(imp)
.cols <- colorRampPalette(c("#C23531","#E8927A","#7BA3CC","#3D6BA8"))(n)

cat("Pan-gene feature importance (n=986, 10 genes):\n")
for (i in 1:n) {
  cat(sprintf("  %-25s Gain=%.1f%%\n", imp$Flab[i], imp$Gain[i]*100))
}

# ── Plot ────────────────────────────────────────────────────────
p <- ggplot(imp, aes(x = Gain * 100, y = Flab)) +
  geom_col(aes(fill = Flab), width = 0.7, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.1f%%", Gain * 100),
                x = Gain * 100 + max(Gain) * 3),
            size = .BASE_FS / .pt, hjust = 0) +
  scale_fill_manual(values = .cols) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = "Gain (%)", y = "",
       title = "XGBoost Feature Importance (Pan-Gene, n=986, 10 genes)") +
  theme_minimal(base_size = .BASE_FS) +
  theme(
    axis.text = element_text(size = .BASE_FS, color = "black"),
    axis.title.x = element_text(size = .BASE_FS),
    plot.title = element_text(size = .BASE_FS, face = "bold", hjust = 0.5),
    legend.position = "none",
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5, 40, 2, 2, unit = "pt"),
    axis.line = element_line(linewidth = 0.3, color = "black"),
    axis.ticks = element_line(linewidth = 0.3, color = "black")
  )

cairo_pdf(file.path(out_dir, "Fig5A_PanGene_FeatureImportance.pdf"),
          width = .FULL_W, height = mm2inch(70), family = "Arial")
print(p)
dev.off()

fi <- file.info(file.path(out_dir, "Fig5A_PanGene_FeatureImportance.pdf"))
cat(sprintf("\nFig5A  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
