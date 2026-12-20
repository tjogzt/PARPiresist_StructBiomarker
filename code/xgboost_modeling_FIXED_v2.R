## ============================================================
## FIXED v2: Multi-Feature XGBoost BRCA Variant Classification
## ============================================================
## Reviewer-driven fixes (2026-08-22):
##  R1-M1 / R3-M2: NO early stopping at all. Fixed nrounds=100.
##    The test fold is never used for model selection.
##  R1-M2 / R3-M2: position-level grouping (GroupKFold by
##    Gene:Position) so variants at the same position never
##    straddle train/test.
##  R3-M2: consistent single protocol for all reported numbers.
## ============================================================

library(dplyr)
library(readr)
library(xgboost)
library(caret)
library(pROC)
library(ggplot2)

setwd("~/jcode/PARPiresist_StructBiomarker")

# ---- 1. Load Integrated Features ----
features <- read.csv("data/processed/features_scored.csv", stringsAsFactors=FALSE)
cat(sprintf("Total variants: %d\n", nrow(features)))
cat(sprintf("  Pathogenic: %d\n", sum(features$Label == 1)))
cat(sprintf("  Benign: %d\n", sum(features$Label == 0)))

# ---- 2. Feature Engineering ----
features <- features %>%
  mutate(
    BLOSUM62 = as.numeric(BLOSUM62),
    Grantham = as.numeric(Grantham),
    Combined_score = as.numeric(Combined_score),
    DDG = as.numeric(DDG)
  )

# ---- 3. Prepare Model Matrix (644 variants) ----
cat("\n=== XGBoost Multi-Feature Model (644 variants, position-grouped, fixed rounds) ===\n")

feature_cols <- c("BLOSUM62", "Grantham", "Combined_score",
                  "Domain_importance", "In_functional_domain",
                  "Is_PPI_interface", "Review_score")

df_a <- features[complete.cases(features[, c(feature_cols, "Label")]), ]
cat(sprintf("Complete cases: %d\n", nrow(df_a)))

X_a <- as.matrix(df_a[, feature_cols])
y_a <- df_a$Label
pos_a <- paste(df_a$Gene, df_a$Position, sep=":")

# ---- 4. Position-Grouped Stratified 5-Fold CV (base R, deterministic) ----
set.seed(49)
pos_groups <- unique(pos_a)
pos_labels <- sapply(pos_groups, function(p) {
  idx <- which(pos_a == p)
  round(mean(y_a[idx]))
})

# Stratified assignment of position groups to 5 folds
grp_fold <- rep(NA, length(pos_groups))
for (lab in sort(unique(pos_labels))) {
  gi <- which(pos_labels == lab)
  gi <- gi[sample(length(gi))]
  grp_fold[gi] <- rep(1:5, length.out = length(gi))
}
names(grp_fold) <- pos_groups
fold_of_variant <- grp_fold[pos_a]

# Fixed hyperparameters, NO early stopping (test fold never used for selection)
params <- list(
  objective = "binary:logistic",
  eval_metric = "auc",
  max_depth = 4,
  eta = 0.05,
  subsample = 0.8,
  colsample_bytree = 0.8,
  nthread = 2
)
NROUNDS <- 100

results_a <- lapply(1:5, function(fold_i) {
  test_idx <- which(fold_of_variant == fold_i)
  train_idx <- which(fold_of_variant != fold_i)
  
  dtr <- xgb.DMatrix(X_a[train_idx, ], label = y_a[train_idx])
  dtest <- xgb.DMatrix(X_a[test_idx, ], label = y_a[test_idx])
  
  model <- xgb.train(params, dtr, nrounds = NROUNDS, verbose = 0)
  
  pred_prob <- predict(model, dtest)
  roc_obj <- roc(y_a[test_idx], pred_prob, quiet = TRUE)
  auc_val <- as.numeric(auc(roc_obj))
  
  pred_class <- ifelse(pred_prob > 0.5, 1, 0)
  cm <- confusionMatrix(factor(pred_class, levels = c(0,1)),
                        factor(y_a[test_idx], levels = c(0,1)))
  
  data.frame(
    fold = paste0("Fold", fold_i),
    auc = auc_val,
    sensitivity = cm$byClass["Sensitivity"],
    specificity = cm$byClass["Specificity"],
    accuracy = cm$overall["Accuracy"],
    n_test = length(test_idx)
  )
})

results_a_df <- bind_rows(results_a)

cat("\n=== Cross-Validation Results (position-grouped, fixed nrounds=100) ===\n")
# Reporting convention: "Mean AUC" is the mean of the 5 per-fold AUCs (mean ± SD across folds).
# This is the number reported in the manuscript (0.880 ± 0.041). The pooled OOF AUC printed
# below (line ~139) is a separate aggregate over all out-of-fold predictions and is used only
# for drawing the Figure 4 ROC; it agrees to rounding (0.880).
print(results_a_df)
cat(sprintf("\nMean AUC: %.4f ± %.4f\n", mean(results_a_df$auc), sd(results_a_df$auc)))
cat(sprintf("Mean Sensitivity: %.4f ± %.4f\n", mean(results_a_df$sensitivity), sd(results_a_df$sensitivity)))
cat(sprintf("Mean Specificity: %.4f ± %.4f\n", mean(results_a_df$specificity), sd(results_a_df$specificity)))

# ---- 5. Full Model + Feature Importance ----
dtrain_full <- xgb.DMatrix(X_a, label = y_a)
set.seed(49)
model_full <- xgb.train(params, dtrain_full, nrounds = NROUNDS, verbose = 0)

importance <- xgb.importance(feature_names = feature_cols, model = model_full)
cat("\n=== Feature Importance ===\n")
print(importance)

# ---- 6. Pooled OOF predictions for ROC ----
all_preds <- data.frame()
for (fold_i in 1:5) {
  test_idx <- which(fold_of_variant == fold_i)
  train_idx <- which(fold_of_variant != fold_i)
  dtr <- xgb.DMatrix(X_a[train_idx, ], label = y_a[train_idx])
  dtest <- xgb.DMatrix(X_a[test_idx, ], label = y_a[test_idx])
  model <- xgb.train(params, dtr, nrounds = NROUNDS, verbose = 0)
  pred_prob <- predict(model, dtest)
  all_preds <- rbind(all_preds, data.frame(
    fold = fold_i, true_label = y_a[test_idx], pred_prob = pred_prob
  ))
}
roc_full <- roc(all_preds$true_label, all_preds$pred_prob, quiet = TRUE)
cat(sprintf("\nPooled OOF AUC: %.4f\n", as.numeric(auc(roc_full))))

# ---- 7. Same-cohort baseline (reviewer R1-M4 / R3-M2) ----
cat("\n=== Same-cohort comparisons (644 variants) ===\n")
# DDG-only on the 30 variants with DDG values (subset of 644)
ddg_avail <- !is.na(features$DDG) & features$Gene %in% c("BRCA1","BRCA2")
ddg_sub <- features[ddg_avail, ]
cat(sprintf("DDG available on %d of 644 variants\n", nrow(ddg_sub)))
if (nrow(ddg_sub) > 20) {
  ddg_roc <- roc(ddg_sub$Label, ddg_sub$DDG, quiet = TRUE)
  cat(sprintf("DDG-only AUC (n=%d): %.4f\n", nrow(ddg_sub), as.numeric(auc(ddg_roc))))
}

# ---- 8. Save Results ----
write.csv(results_a_df, "results/cv_results_xgboost_644_FIXED.csv", row.names = FALSE)
write.csv(importance, "results/feature_importance_xgboost_FIXED.csv", row.names = FALSE)
write.csv(all_preds, "results/all_predictions_xgboost_FIXED.csv", row.names = FALSE)

ddg_auc_val <- if (exists("ddg_roc")) as.numeric(auc(ddg_roc)) else NA
comparison_fixed <- data.frame(
  Model = c("DDG-only (computable subset)", "Multi-feature XGBoost (644, fixed CV)"),
  N = c(nrow(ddg_sub), nrow(df_a)),
  AUC = c(ddg_auc_val, mean(results_a_df$auc))
)
write.csv(comparison_fixed, "results/model_comparison_FIXED.csv", row.names = FALSE)

cat("\n✅ FIXED results saved: cv_results_xgboost_644_FIXED.csv\n")
