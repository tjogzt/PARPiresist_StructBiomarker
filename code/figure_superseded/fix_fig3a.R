## Fig3A v2: XGBoost ROC — CV mean AUC annotation
## Fix: use 5-fold CV mean AUC (0.852) instead of pooled AUC
library(pROC)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4

.HALF_W <- 85 / 25.4
.CN_P   <- "#C23531"
.CN_GRAY <- "#5D6468"

set.seed(49)

# ── Load pooled predictions (for the curve) ─────────────────────
xgb_preds <- read.csv("results/all_predictions_xgboost.csv")
roc3 <- roc(xgb_preds$true_label, xgb_preds$pred_prob, quiet = TRUE)

# ── Read CV mean AUC ────────────────────────────────────────────
cv_res <- read.csv("results/cv_results_xgboost_644.csv")
auc_cv <- mean(cv_res$auc)   # 0.852
n_variants <- nrow(xgb_preds)

cat(sprintf("Pooled AUC: %.3f  |  CV mean AUC: %.3f ± %.3f  |  n=%d\n",
  auc(roc3), auc_cv, sd(cv_res$auc), n_variants))

# ── Plot ────────────────────────────────────────────────────────
cairo_pdf(file.path(out_dir, "Fig3A_ROC_XGBoost.pdf"),
          width = .HALF_W, height = .HALF_W * 1.1, family = "Arial")
par(mar = c(3.5, 3.5, 2.5, 1), mgp = c(2, 0.5, 0),
    cex = 0.7, cex.axis = 0.65, cex.lab = 0.7, cex.main = 0.75,
    family = "Arial")

plot.roc(roc3, col = .CN_P, lwd = 2, legacy.axes = TRUE,
  main = sprintf("XGBoost ROC (AUC=%.3f)", auc_cv))
abline(a = 0, b = 1, lty = 3, col = .CN_GRAY, lwd = 0.5)
legend("bottomright",
  legend = c(sprintf("5-fold CV mean, n=%d", n_variants),
             sprintf("AUC = %.3f ± %.3f", auc_cv, sd(cv_res$auc))),
  col = c(.CN_P, NA), lwd = c(2, NA), cex = 0.5, bty = "n")
dev.off()

fi <- file.info(file.path(out_dir, "Fig3A_ROC_XGBoost.pdf"))
cat(sprintf("Fig3A  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
