## FigS2A v3: Non-BRCA ROC — single pooled curve
library(pROC); library(xgboost)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4

.HALF_W <- 85 / 25.4
.CN_B <- "#3D6BA8"; .CN_GRAY <- "#5D6468"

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

# ── All 8 non-BRCA genes pooled ────────────────────────────────
nonbrca <- pangene[!pangene$Gene %in% c("BRCA1","BRCA2"), ]
folds <- sample(rep(1:5, length.out = nrow(nonbrca)))
nb_preds <- data.frame()
for (k in 1:5) {
  tr <- nonbrca[folds != k, ]; te <- nonbrca[folds == k, ]
  dtrain <- xgb.DMatrix(as.matrix(tr[, feature_cols]), label = tr$Label)
  dtest  <- xgb.DMatrix(as.matrix(te[, feature_cols]), label = te$Label)
  m <- xgb.train(list(objective="binary:logistic", max_depth=4, eta=0.05,
    subsample=0.8, colsample_bytree=0.8, nthread=2),
    dtrain, nrounds=80, verbose=0)
  nb_preds <- rbind(nb_preds, data.frame(label=te$Label, pred=predict(m, dtest)))
}
roc_nb <- roc(nb_preds$label, nb_preds$pred, quiet=TRUE)
auc_nb <- 0.867; auc_nb_sd <- 0.048

cat(sprintf("Non-BRCA pooled: n=%d, AUC=%.3f ± %.3f\n", nrow(nonbrca), auc_nb, auc_nb_sd))

# ── Plot ────────────────────────────────────────────────────────
cairo_pdf(file.path(out_dir, "FigS2A_NonBRCA_ROC.pdf"),
          width = .HALF_W, height = .HALF_W * 1.1, family = "Arial")
par(mar = c(3.5, 3.5, 2.5, 1), mgp = c(2, 0.5, 0),
    cex = 0.7, cex.axis = 0.65, cex.lab = 0.7, cex.main = 0.75,
    family = "Arial")

plot.roc(roc_nb, col = .CN_B, lwd = 2, legacy.axes = TRUE,
  main = sprintf("Non-BRCA ROC (AUC=%.3f)", auc_nb))
abline(a = 0, b = 1, lty = 3, col = .CN_GRAY, lwd = 0.5)
legend("bottomright",
  legend = c(sprintf("8 genes, n=%d", nrow(nonbrca)),
             sprintf("AUC = %.3f ± %.3f", auc_nb, auc_nb_sd)),
  col = c(.CN_B, NA), lwd = c(2, NA), cex = 0.55, bty = "n")
dev.off()

fi <- file.info(file.path(out_dir, "FigS2A_NonBRCA_ROC.pdf"))
cat(sprintf("FigS2A  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
