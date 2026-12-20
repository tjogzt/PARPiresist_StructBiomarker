#!/usr/bin/env Rscript
## Figure 4 redraw: primary six-feature model, 630 unique BRCA variants.
## (a) Mean ROC across 30 repeats of position-grouped 5-fold CV.
## (b) Gain importance from the model trained on all 630 variants.
suppressMessages({library(xgboost); library(pROC)})
setwd(Sys.getenv("PROJECT_ROOT", "."))

d <- read.csv("data/processed/dedup_v1/features_brca_dedup_v1.csv")
stopifnot(nrow(d) == 630)
FEATS <- c("BLOSUM62", "Grantham", "Combined_score", "Domain_importance",
           "In_functional_domain", "Is_PPI_interface")
LABELS <- c(BLOSUM62 = "BLOSUM62", Grantham = "Grantham",
            Combined_score = "Combined score",
            Domain_importance = "Domain importance",
            In_functional_domain = "In functional domain",
            Is_PPI_interface = "PPI interface")
params <- list(objective = "binary:logistic", eval_metric = "auc",
               max_depth = 4, eta = 0.05, subsample = 0.8,
               colsample_bytree = 0.8, nthread = 2)

make_fold <- function(d, seed) {
  set.seed(seed)
  pos <- paste(d$Gene, d$Position, sep = ":")
  groups <- unique(pos)
  lab <- sapply(groups, function(p) round(mean(d$Label[pos == p])))
  gf <- rep(NA_integer_, length(groups))
  for (l in sort(unique(lab))) {
    gi <- which(lab == l); gi <- gi[sample(length(gi))]
    gf[gi] <- rep(1:5, length.out = length(gi))
  }
  names(gf) <- groups
  gf[pos]
}

oof_pred <- function(seed) {
  fold <- make_fold(d, seed)
  X <- as.matrix(d[, FEATS]); y <- d$Label
  pred <- rep(NA_real_, nrow(d))
  for (k in 1:5) {
    tr <- which(fold != k); te <- which(fold == k)
    m <- xgb.train(params, xgb.DMatrix(X[tr, ], label = y[tr]),
                   nrounds = 100, verbose = 0)
    pred[te] <- predict(m, xgb.DMatrix(X[te, ]))
  }
  pred
}

seeds <- c(49, 1:29)
grid <- seq(0, 1, length.out = 201)
tpr_mat <- sapply(seeds, function(s) {
  r <- pROC::roc(d$Label, oof_pred(s), quiet = TRUE)
  approx(1 - r$specificities, r$sensitivities, xout = grid,
         ties = "ordered", rule = 2)$y
})
mean_tpr <- rowMeans(tpr_mat)
lo_tpr <- apply(tpr_mat, 1, quantile, probs = 0.025)
hi_tpr <- apply(tpr_mat, 1, quantile, probs = 0.975)

set.seed(49)
full <- xgb.train(params,
                  xgb.DMatrix(as.matrix(d[, FEATS]), label = d$Label),
                  nrounds = 100, verbose = 0)
imp <- xgb.importance(FEATS, model = full)
imp$label <- LABELS[imp$Feature]
imp <- imp[order(imp$Gain), ]
write.csv(imp, "results/dedup_v1_rerun/fig4_feature_importance_six.csv",
          row.names = FALSE)

out <- "submission_preparation/my_manuscript/figures_final/Figure4_ML_model.pdf"
pdf(out, width = 7.2, height = 3.4)
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.2, 1.0), cex.axis = 0.85,
    cex.lab = 0.95)
plot(grid, mean_tpr, type = "n", xlim = c(0, 1), ylim = c(0, 1),
     xlab = "False positive rate (1 - specificity)",
     ylab = "True positive rate (sensitivity)", main = "a")
polygon(c(grid, rev(grid)), c(lo_tpr, rev(hi_tpr)),
        col = adjustcolor("steelblue", alpha.f = 0.18), border = NA)
lines(grid, mean_tpr, col = "steelblue", lwd = 2.2)
abline(0, 1, lty = 2, col = "grey55")
points(1 - 0.900, 0.678, pch = 19, col = "firebrick", cex = 1.1)
legend("bottomright", bty = "n", cex = 0.8,
       legend = c("Six-feature primary, AUC 0.870",
                  "0.5 threshold: Sens 0.678, Spec 0.900"))
par(mar = c(4.2, 8.2, 2.2, 1.0))
bp <- barplot(100 * imp$Gain, horiz = TRUE, names.arg = imp$label,
              las = 1, col = "steelblue", border = NA,
              xlab = "Gain (%)", main = "b",
              xlim = c(0, max(100 * imp$Gain) * 1.22))
text(100 * imp$Gain, bp, sprintf("%.1f%%", 100 * imp$Gain),
     pos = 4, cex = 0.8)
dev.off()
cat("wrote", out, "\n")
print(imp[, c("Feature", "Gain", "Cover", "Frequency")])
