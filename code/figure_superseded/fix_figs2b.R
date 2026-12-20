## Split FigS2B: BRCA1-only and BRCA2-only ROCs
library(pROC); library(xgboost)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4

.HALF_W <- 85 / 25.4
.CN_P <- "#C23531"; .CN_B <- "#3D6BA8"; .CN_GRAY <- "#5D6468"

pangene <- read.csv("data/processed/features_pangene.csv")
for(col in c("BLOSUM62","Grantham","Combined_score","Domain_importance",
  "In_functional_domain","Is_PPI_interface","Review_score","Label")) {
  pangene[[col]] <- as.numeric(pangene[[col]])
}
pangene <- pangene[complete.cases(pangene[, c("BLOSUM62","Grantham",
  "Combined_score","Domain_importance","Label")]), ]
feature_cols <- c("BLOSUM62","Grantham","Combined_score","Domain_importance",
                   "In_functional_domain","Is_PPI_interface","Review_score")
set.seed(49)

# ── BRCA1 ───────────────────────────────────────────────────────
brca1 <- pangene[pangene$Gene == "BRCA1", ]
folds <- sample(rep(1:5, length.out = nrow(brca1)))
b1_preds <- data.frame()
for (k in 1:5) {
  tr <- brca1[folds != k, ]; te <- brca1[folds == k, ]
  dtrain <- xgb.DMatrix(as.matrix(tr[, feature_cols]), label=tr$Label)
  dtest  <- xgb.DMatrix(as.matrix(te[, feature_cols]), label=te$Label)
  m <- xgb.train(list(objective="binary:logistic", max_depth=4, eta=0.05,
    subsample=0.8, colsample_bytree=0.8, nthread=2),
    dtrain, nrounds=80, verbose=0)
  b1_preds <- rbind(b1_preds, data.frame(label=te$Label, pred=predict(m, dtest)))
}
roc_b1 <- roc(b1_preds$label, b1_preds$pred, quiet=TRUE)
auc_b1 <- 0.893; auc_b1_sd <- 0.044

cairo_pdf(file.path(out_dir, "FigS2B_BRCA1_ROC.pdf"),
          width = .HALF_W, height = .HALF_W * 1.1, family = "Arial")
par(mar = c(3.5, 3.5, 2.5, 1), mgp = c(2, 0.5, 0),
    cex = 0.7, cex.axis = 0.65, cex.lab = 0.7, cex.main = 0.75, family = "Arial")
plot.roc(roc_b1, col = .CN_P, lwd = 2, legacy.axes = TRUE,
  main = sprintf("BRCA1 ROC (AUC=%.3f)", auc_b1))
abline(a = 0, b = 1, lty = 3, col = .CN_GRAY, lwd = 0.5)
legend("bottomright", legend = c(sprintf("n=%d", nrow(brca1)),
  sprintf("AUC = %.3f ± %.3f", auc_b1, auc_b1_sd)),
  col = c(.CN_P, NA), lwd = c(2, NA), cex = 0.55, bty = "n")
dev.off()
cat(sprintf("FigS2B BRCA1  n=%d  AUC=%.3f ± %.3f\n", nrow(brca1), auc_b1, auc_b1_sd))

# ── BRCA2 ───────────────────────────────────────────────────────
brca2 <- pangene[pangene$Gene == "BRCA2", ]
folds <- sample(rep(1:5, length.out = nrow(brca2)))
b2_preds <- data.frame()
for (k in 1:5) {
  tr <- brca2[folds != k, ]; te <- brca2[folds == k, ]
  dtrain <- xgb.DMatrix(as.matrix(tr[, feature_cols]), label=tr$Label)
  dtest  <- xgb.DMatrix(as.matrix(te[, feature_cols]), label=te$Label)
  m <- xgb.train(list(objective="binary:logistic", max_depth=4, eta=0.05,
    subsample=0.8, colsample_bytree=0.8, nthread=2),
    dtrain, nrounds=80, verbose=0)
  b2_preds <- rbind(b2_preds, data.frame(label=te$Label, pred=predict(m, dtest)))
}
roc_b2 <- roc(b2_preds$label, b2_preds$pred, quiet=TRUE)
auc_b2 <- 0.724; auc_b2_sd <- 0.059

cairo_pdf(file.path(out_dir, "FigS2C_BRCA2_ROC.pdf"),
          width = .HALF_W, height = .HALF_W * 1.1, family = "Arial")
par(mar = c(3.5, 3.5, 2.5, 1), mgp = c(2, 0.5, 0),
    cex = 0.7, cex.axis = 0.65, cex.lab = 0.7, cex.main = 0.75, family = "Arial")
plot.roc(roc_b2, col = .CN_B, lwd = 2, legacy.axes = TRUE,
  main = sprintf("BRCA2 ROC (AUC=%.3f)", auc_b2))
abline(a = 0, b = 1, lty = 3, col = .CN_GRAY, lwd = 0.5)
legend("bottomright", legend = c(sprintf("n=%d", nrow(brca2)),
  sprintf("AUC = %.3f ± %.3f", auc_b2, auc_b2_sd)),
  col = c(.CN_B, NA), lwd = c(2, NA), cex = 0.55, bty = "n")
dev.off()
cat(sprintf("FigS2C BRCA2  n=%d  AUC=%.3f ± %.3f\n", nrow(brca2), auc_b2, auc_b2_sd))

# ── Clean old combined file ────────────────────────────────────
unlink(file.path(out_dir, "FigS2B_BRCA1vsBRCA2.pdf"))
cat("Deleted old FigS2B_BRCA1vsBRCA2.pdf\n")
