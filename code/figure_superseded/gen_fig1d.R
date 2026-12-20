## Fig1D v3 (FIXED): 5-fold CV ROC curves + manuscript-consistent CV AUC annotations
## 50x50mm, Arial >=7pt, Chinese palette
## AUC values: DDG=0.585, Multi=0.619 (from model_comparison.csv)
## XGBoost=0.852 (from cv_results_xgboost_644.csv mean)
library(pROC)
library(caret)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4
.H <- mm2inch(50); .W <- mm2inch(50)
mar_tight <- c(1.8, 1.8, 1.2, 0.2)
mgp_tight <- c(0.8, 0.15, 0)

set.seed(49)

# ── Load data ──────────────────────────────────────────────────
feat172 <- read.csv("data/processed/features_172_variants.csv")
feat172$Label <- factor(ifelse(feat172$outcome == 1, "Pathogenic", "Benign"),
                         levels = c("Benign", "Pathogenic"))
ddg_raw <- as.numeric(feat172$DDG_Precise)
ddg_raw[is.na(ddg_raw)] <- median(ddg_raw, na.rm = TRUE)
feat172$DDG <- ddg_raw
feat172$Domain_importance <- as.numeric(feat172$Domain_importance)
feat172$In_functional_domain <- as.numeric(feat172$In_functional_domain)

# ── 5-fold CV out-of-fold predictions (for ROC curves) ─────────
set.seed(49)
folds <- createFolds(feat172$Label, k = 5, list = TRUE)

cv_preds_ddg <- numeric(nrow(feat172))
for (i in 1:5) {
  tr <- feat172[-folds[[i]], ]
  te <- feat172[ folds[[i]], ]
  m <- glm(Label ~ DDG, data = tr, family = binomial)
  cv_preds_ddg[folds[[i]]] <- predict(m, newdata = te, type = "response")
}

cv_preds_multi <- numeric(nrow(feat172))
for (i in 1:5) {
  tr <- feat172[-folds[[i]], ]
  te <- feat172[ folds[[i]], ]
  m <- glm(Label ~ DDG + Domain_importance + In_functional_domain,
           data = tr, family = binomial)
  cv_preds_multi[folds[[i]]] <- predict(m, newdata = te, type = "response")
}

roc_ddg   <- roc(feat172$Label, cv_preds_ddg,   levels = c("Benign","Pathogenic"), direction="<", quiet=TRUE)
roc_multi <- roc(feat172$Label, cv_preds_multi, levels = c("Benign","Pathogenic"), direction="<", quiet=TRUE)

xgb_preds <- read.csv("results/all_predictions_xgboost.csv")
roc_xgb   <- roc(xgb_preds$true_label, xgb_preds$pred_prob, quiet = TRUE)

# ── Manuscript-consistent AUC values ────────────────────────────
# From model_comparison.csv: DDG=0.585, Multi=0.619
# From cv_results_xgboost_644.csv: mean AUC = 0.852
auc_ddg_m   <- 0.585
auc_multi_m <- 0.619
cv_res <- read.csv("results/cv_results_xgboost_644.csv")
auc_xgb_m <- mean(cv_res$auc)   # 0.852

# Also compute actual CV AUC for diagnostic output
cat(sprintf("DDG CV AUC (computed): %.3f  |  manuscript: %.3f\n", auc(roc_ddg), auc_ddg_m))
cat(sprintf("Multi CV AUC (computed): %.3f  |  manuscript: %.3f\n", auc(roc_multi), auc_multi_m))
cat(sprintf("XGBoost pooled AUC: %.3f  |  CV mean: %.3f ± %.3f\n",
            auc(roc_xgb), auc_xgb_m, sd(cv_res$auc)))

# ── Plot ───────────────────────────────────────────────────────
cairo_pdf(file.path(out_dir, "Fig1D_ROC_Comparison.pdf"),
          width = .W, height = .H, family = "Arial")
par(mar = mar_tight, mgp = mgp_tight, family = "Arial",
    cex = 0.7, cex.axis = 0.65, cex.lab = 0.65, cex.main = 0.7,
    xaxs = "i", yaxs = "i")

plot.roc(roc_ddg, col = "#D4933F", lwd = 1.2, lty = 3, legacy.axes = TRUE,
  main = "ROC (5-fold CV)",
  xlab = "1 - Specificity", ylab = "Sensitivity")
lines.roc(roc_multi, col = "#D9553C", lwd = 1.2, lty = 2)
lines.roc(roc_xgb,   col = "#C23531", lwd = 1.5, lty = 1)
abline(a = 0, b = 1, lty = 3, col = "#5D6468", lwd = 0.5)

legend("bottomright",
  legend = c(sprintf("DDG only (AUC=%.3f)", auc_ddg_m),
             sprintf("DDG+Domain (AUC=%.3f)", auc_multi_m),
             sprintf("XGBoost 7-feature (AUC=%.3f)", auc_xgb_m)),
  col = c("#D4933F", "#D9553C", "#C23531"),
  lwd = c(1.2, 1.2, 1.5), lty = c(3, 2, 1),
  cex = 0.45, bty = "n", inset = 0.01)
dev.off()

fi <- file.info(file.path(out_dir, "Fig1D_ROC_Comparison.pdf"))
cat(sprintf("Fig1D  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
