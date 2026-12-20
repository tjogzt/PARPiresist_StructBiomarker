## ============================================================
## Reviewer-requested matched-cohort comparisons (R1-M4/R3-M2)
## 1) XGBoost position-grouped CV on the 633 AlphaMissense-matched subset
##    => true same-cohort comparison vs AlphaMissense AUC 0.957
## ============================================================

library(dplyr)
library(readr)
library(xgboost)
library(caret)
library(pROC)

setwd("~/jcode/PARPiresist_StructBiomarker")

feature_cols <- c("BLOSUM62", "Grantham", "Combined_score",
                  "Domain_importance", "In_functional_domain",
                  "Is_PPI_interface", "Review_score")

params <- list(objective = "binary:logistic", eval_metric = "auc",
               max_depth = 4, eta = 0.05, subsample = 0.8,
               colsample_bytree = 0.8, nthread = 2)
NROUNDS <- 100

# ---------- 633 matched subset ----------
fs <- read.csv("data/processed/features_scored.csv", stringsAsFactors = FALSE)
am <- read.csv("data/processed/features_with_am.csv", stringsAsFactors = FALSE)

# Build keys
fs$key <- paste(fs$Gene, fs$Position, fs$Ref_AA, fs$Alt_AA, sep = ":")
am$key <- paste(am$Gene, am$Position, am$Ref_AA, am$Alt_AA, sep = ":")

# Subset features to the 633 matched variants
sub <- fs[fs$key %in% am$key, ]
cat(sprintf("633-matched subset: %d variants (%d P, %d B)\n",
            nrow(sub), sum(sub$Label == 1), sum(sub$Label == 0)))

X <- as.matrix(sub[, feature_cols])
y <- sub$Label
pos <- paste(sub$Gene, sub$Position, sep = ":")

# Position-grouped stratified 5-fold CV (same protocol as FIXED v2)
set.seed(49)
pos_groups <- unique(pos)
pos_labels <- sapply(pos_groups, function(p) {
  idx <- which(pos == p)
  round(mean(y[idx]))
})
grp_fold <- rep(NA, length(pos_groups))
for (lab in sort(unique(pos_labels))) {
  gi <- which(pos_labels == lab)
  gi <- gi[sample(length(gi))]
  grp_fold[gi] <- rep(1:5, length.out = length(gi))
}
names(grp_fold) <- pos_groups
fold_of_variant <- grp_fold[pos]

results <- lapply(1:5, function(fold_i) {
  test_idx <- which(fold_of_variant == fold_i)
  train_idx <- which(fold_of_variant != fold_i)
  dtr <- xgb.DMatrix(X[train_idx, ], label = y[train_idx])
  dte <- xgb.DMatrix(X[test_idx, ], label = y[test_idx])
  model <- xgb.train(params, dtr, nrounds = NROUNDS, verbose = 0)
  pred <- predict(model, dte)
  roc_obj <- roc(y[test_idx], pred, quiet = TRUE)
  auc_val <- as.numeric(auc(roc_obj))
  pred_class <- ifelse(pred > 0.5, 1, 0)
  cm <- confusionMatrix(factor(pred_class, levels = c(0,1)),
                        factor(y[test_idx], levels = c(0,1)))
  data.frame(fold = fold_i, auc = auc_val,
             sensitivity = cm$byClass["Sensitivity"],
             specificity = cm$byClass["Specificity"])
})
res_df <- bind_rows(results)

cat("\n=== XGBoost on 633 matched subset (position-grouped CV) ===\n")
print(res_df)
cat(sprintf("\nMean AUC: %.4f ± %.4f\n", mean(res_df$auc), sd(res_df$auc)))
cat(sprintf("Mean Sens: %.4f, Mean Spec: %.4f\n",
            mean(res_df$sensitivity), mean(res_df$specificity)))

# AlphaMissense on same subset
am_sub <- am[am$key %in% fs$key, ]
am_roc <- roc(am_sub$Label, am_sub$am_score, quiet = TRUE)
cat(sprintf("AlphaMissense AUC on same 633: %.4f\n", as.numeric(auc(am_roc))))
am_pred <- ifelse(am_sub$am_score >= 0.564, 1, 0)
am_cm <- confusionMatrix(factor(am_pred, levels = c(0,1)),
                         factor(am_sub$Label, levels = c(0,1)))
cat(sprintf("AlphaMissense sens=%.4f spec=%.4f\n",
            am_cm$byClass["Sensitivity"], am_cm$byClass["Specificity"]))

# Save
write.csv(res_df, "results/cv_results_xgboost_633_matched_FIXED.csv", row.names = FALSE)
cat("\n✅ Saved results/cv_results_xgboost_633_matched_FIXED.csv\n")
