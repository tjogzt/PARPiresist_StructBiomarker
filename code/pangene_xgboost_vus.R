## ============================================================
## Part A+B: Pan-Gene XGBoost + VUS Reclassification Prediction
## ============================================================

library(dplyr)
library(xgboost)
library(caret)
library(pROC)
library(ggplot2)

setwd("~/jcode/PARPiresist_StructBiomarker")

# ============================================================
# PART A: PAN-GENE XGBOOST
# ============================================================

features <- read.csv("data/processed/features_pangene.csv")
cat(sprintf("\nTotal pan-gene variants: %d\n", nrow(features)))
cat(sprintf("Genes: %s\n", paste(unique(features$Gene), collapse=", ")))
print(table(features$Gene, features$Label))

feature_cols <- c("BLOSUM62", "Grantham", "Combined_score", "Domain_importance", 
                   "In_functional_domain", "Is_PPI_interface", "Review_score")

# Ensure all feature columns are numeric
features <- features %>%
  mutate(across(all_of(feature_cols), as.numeric))

xgb_params <- list(
  objective = "binary:logistic", eval_metric = "auc",
  max_depth = 4, eta = 0.05, subsample = 0.8, colsample_bytree = 0.8, nthread = 2
)

run_xgb_cv <- function(df, label_col="Label", fc=feature_cols, 
                        k=5, nrounds=100, seed=42) {
  # FIXED v2 (2026-08-22, reviewer R1-M1/R1-M2/R3-M2):
  #  (1) position-level grouping: variants at the same protein
  #      position always stay in the same fold
  #  (2) NO early stopping. Fixed nrounds. The test fold is never
  #      used for model selection.
  set.seed(seed)
  df$pos_key <- paste(df$Gene, df$Position, sep=":")
  pos_groups <- unique(df$pos_key)
  pos_labels <- sapply(pos_groups, function(p) {
    idx <- which(df$pos_key == p)
    round(mean(as.numeric(df[[label_col]][idx])))
  })
  grp_fold <- rep(NA, length(pos_groups))
  for (lab in sort(unique(pos_labels))) {
    gi <- which(pos_labels == lab)
    gi <- gi[sample(length(gi))]
    grp_fold[gi] <- rep(1:k, length.out = length(gi))
  }
  names(grp_fold) <- pos_groups
  fold_of_variant <- grp_fold[df$pos_key]
  
  result_list <- list()
  for(fold_i in 1:k) {
    test_idx <- which(fold_of_variant == fold_i)
    train_idx <- which(fold_of_variant != fold_i)
    
    X_train <- as.matrix(sapply(df[train_idx, fc, drop=FALSE], as.numeric))
    y_train <- as.numeric(df[train_idx, label_col])
    X_test <- as.matrix(sapply(df[test_idx, fc, drop=FALSE], as.numeric))
    y_test <- as.numeric(df[test_idx, label_col])
    
    dtr <- xgb.DMatrix(X_train, label=y_train)
    dtest <- xgb.DMatrix(X_test, label=y_test)
    
    # fixed rounds, NO early stopping
    model <- xgb.train(xgb_params, dtr, nrounds=nrounds, verbose=0)
    
    pred_prob <- predict(model, dtest)
    roc_obj <- roc(y_test, pred_prob, quiet=TRUE)
    auc_val <- as.numeric(auc(roc_obj))
    
    pred_class <- ifelse(pred_prob > 0.5, 1, 0)
    cm <- confusionMatrix(factor(pred_class, levels=c(0,1)),
                          factor(y_test, levels=c(0,1)))
    
    result_list[[fold_i]] <- data.frame(
      fold=fold_i, auc=auc_val,
      sensitivity=as.numeric(cm$byClass["Sensitivity"]),
      specificity=as.numeric(cm$byClass["Specificity"]),
      n_test=length(y_test), stringsAsFactors=FALSE
    )
  }
  do.call(rbind, result_list)
}

# --- A1: BRCA-only model (benchmark) ---
cat("\n=== A1: BRCA-only (n=644) ===\n")
brca_df <- features %>% filter(Gene %in% c("BRCA1", "BRCA2")) %>%
  filter(complete.cases(.[, feature_cols]))
brca_cv <- run_xgb_cv(brca_df)
cat(sprintf("AUC: %.3f ± %.3f\n", mean(brca_cv$auc), sd(brca_cv$auc)))
cat(sprintf("Sens: %.3f, Spec: %.3f\n", mean(brca_cv$sensitivity), mean(brca_cv$specificity)))

# --- A2: ATM-only model ---
atm_data <- features %>% filter(Gene == "ATM")
cat(sprintf("=== A2: ATM-only (n=%d) ===\n", nrow(atm_data)))
atm_df <- features %>% filter(Gene == "ATM") %>%
  filter(complete.cases(.[, feature_cols]))
cat(sprintf("N=%d (P=%d, B=%d)\n", nrow(atm_df), sum(atm_df$Label==1), sum(atm_df$Label==0)))
if(nrow(atm_df) >= 20) {
  atm_cv <- run_xgb_cv(atm_df)
  cat(sprintf("AUC: %.3f ± %.3f\n", mean(atm_cv$auc), sd(atm_cv$auc)))
  cat(sprintf("Sens: %.3f, Spec: %.3f\n", mean(atm_cv$sensitivity), mean(atm_cv$specificity)))
} else {
  cat("Insufficient samples for CV\n")
  atm_cv <- NULL
}

# --- A3: Pooled non-BRCA genes ---
cat("\n=== A3: Pooled non-BRCA HRD genes ===\n")
nonbrca_df <- features %>% filter(!Gene %in% c("BRCA1", "BRCA2")) %>%
  filter(complete.cases(.[, feature_cols]))
cat(sprintf("N=%d (P=%d, B=%d)\n", nrow(nonbrca_df), sum(nonbrca_df$Label==1), sum(nonbrca_df$Label==0)))
cat(sprintf("Genes: %s\n", paste(unique(nonbrca_df$Gene), collapse=", ")))

if(nrow(nonbrca_df) >= 30) {
  nonbrca_cv <- run_xgb_cv(nonbrca_df)
  cat(sprintf("AUC: %.3f ± %.3f\n", mean(nonbrca_cv$auc), sd(nonbrca_cv$auc)))
  cat(sprintf("Sens: %.3f, Spec: %.3f\n", mean(nonbrca_cv$sensitivity), mean(nonbrca_cv$specificity)))
} else {
  cat("Insufficient samples for CV\n")
  nonbrca_cv <- NULL
}

# --- A4: Combined ALL genes ---
cat("\n=== A4: All genes combined ===\n")
all_df <- features %>% filter(complete.cases(.[, feature_cols]))
cat(sprintf("N=%d (P=%d, B=%d)\n", nrow(all_df), sum(all_df$Label==1), sum(all_df$Label==0)))
all_cv <- run_xgb_cv(all_df)
cat(sprintf("AUC: %.3f ± %.3f\n", mean(all_cv$auc), sd(all_cv$auc)))
cat(sprintf("Sens: %.3f, Spec: %.3f\n", mean(all_cv$sensitivity), mean(all_cv$specificity)))

# --- A5: Train final model on all genes; feature importance ---
set.seed(49)
dtrain_all <- xgb.DMatrix(as.matrix(all_df[, feature_cols]), label=all_df$Label)
model_all <- xgb.train(xgb_params, dtrain_all, nrounds=100, verbose=0)
importance_all <- xgb.importance(feature_names=feature_cols, model=model_all)
cat("\n=== Feature Importance (Pan-Gene) ===\n")
print(importance_all)

# ============================================================
# PART B: VUS RECLASSIFICATION PREDICTION
# ============================================================

cat("\n========================================\n")
cat("PART B: VUS Reclassification Prediction\n")
cat("========================================\n")

# Load VUS data
vus_file <- "data/processed/brca_vus_with_features.csv"
if(file.exists(vus_file)) {
  vus_df <- read.csv(vus_file)
  cat(sprintf("VUS total: %d\n", nrow(vus_df)))
  
  # Ensure feature columns exist (create missing ones)
  for(col in feature_cols) {
    if(!col %in% names(vus_df)) {
      vus_df[[col]] <- 0
    }
  }
  
  vus_complete <- vus_df[complete.cases(vus_df[, feature_cols]), ]
  cat(sprintf("VUS complete features: %d\n", nrow(vus_complete)))
  
  # Predict
  X_vus <- as.matrix(vus_complete[, feature_cols])
  dvus <- xgb.DMatrix(X_vus)
  vus_complete$Pred_Prob <- predict(model_all, dvus)
  vus_complete$Pred_Class <- ifelse(vus_complete$Pred_Prob > 0.5, "Likely_Pathogenic", "Likely_Benign")
  
  # Summary
  cat(sprintf("\nVUS Prediction Summary:\n"))
  cat(sprintf("  Predicted Pathogenic (prob>0.5): %d (%.1f%%)\n",
      sum(vus_complete$Pred_Prob > 0.5),
      100*sum(vus_complete$Pred_Prob > 0.5)/nrow(vus_complete)))
  cat(sprintf("  Predicted Benign (prob<0.5):    %d (%.1f%%)\n",
      sum(vus_complete$Pred_Prob <= 0.5),
      100*sum(vus_complete$Pred_Prob <= 0.5)/nrow(vus_complete)))
  
  # High-confidence VUS predictions
  high_conf_vus <- vus_complete %>% filter(Pred_Prob > 0.8 | Pred_Prob < 0.2)
  cat(sprintf("  High-confidence VUS (prob>0.8 or <0.2): %d (%.1f%%)\n",
      nrow(high_conf_vus), 100*nrow(high_conf_vus)/nrow(vus_complete)))
  
  # Top VUS candidates for reclassification
  cat("\n=== Top 10 VUS Most Likely Pathogenic ===\n")
  top_path <- vus_complete %>% arrange(desc(Pred_Prob)) %>% head(10)
  for(i in 1:nrow(top_path)) {
    cat(sprintf("  %d. %s %s: prob=%.3f, BLOSUM62=%.0f, Grantham=%d, Domain=%s\n",
        i, top_path$Gene[i], top_path$AA_Change[i],
        top_path$Pred_Prob[i], top_path$BLOSUM62[i], 
        as.integer(top_path$Grantham[i]), top_path$Domain[i]))
  }
  
  cat("\n=== Top 10 VUS Most Likely Benign ===\n")
  top_benign <- vus_complete %>% arrange(Pred_Prob) %>% head(10)
  for(i in 1:nrow(top_benign)) {
    cat(sprintf("  %d. %s %s: prob=%.3f, BLOSUM62=%.0f, Grantham=%d, Domain=%s\n",
        i, top_benign$Gene[i], top_benign$AA_Change[i],
        top_benign$Pred_Prob[i], top_benign$BLOSUM62[i],
        as.integer(top_benign$Grantham[i]), top_benign$Domain[i]))
  }
  
  # Save predictions
  write.csv(vus_complete, "results/vus_predictions.csv", row.names=FALSE)
  cat(sprintf("\n✅ Saved %d VUS predictions to results/vus_predictions.csv\n", nrow(vus_complete)))
  
  # Distribution plot
  pdf("results/figures/Fig_VUS_Prediction_Distribution.pdf", width=10, height=6)
  par(mfrow=c(1,2))
  
  # Histogram of VUS predictions vs training data
  hist(vus_complete$Pred_Prob, breaks=40, col="#fdae61", border="white",
       main=sprintf("VUS Predictions (n=%d)", nrow(vus_complete)),
       xlab="Predicted Pathogenicity Probability", xlim=c(0,1))
  abline(v=0.5, col="red", lwd=2, lty=2)
  
  # Compare with training distribution
  train_probs <- predict(model_all, xgb.DMatrix(as.matrix(all_df[, feature_cols])))
  train_df <- data.frame(prob=train_probs, label=all_df$Label)
  boxplot(prob ~ label, data=train_df, col=c("#66c2a5", "#fc8d62"),
          names=c("Benign", "Pathogenic"), ylab="Predicted Probability",
          main="Training Set Predictions")
  
  dev.off()
  cat("✅ VUS figure saved.\n")
  
} else {
  cat("VUS file not found. Run vus_prediction.py first.\n")
}

# ============================================================
# FINAL SUMMARY TABLE
# ============================================================

cat("\n========================================\n")
cat("FINAL COMPARISON TABLE\n")
cat("========================================\n\n")

results_summary <- data.frame(
  Experiment = c("BRCA-only (benchmark)", "ATM-only", "Pooled non-BRCA", "All genes combined"),
  N = c(nrow(brca_df), 
        if(!is.null(atm_cv)) nrow(atm_df) else NA,
        if(!is.null(nonbrca_cv)) nrow(nonbrca_df) else NA,
        nrow(all_df)),
  AUC = c(mean(brca_cv$auc), 
          if(!is.null(atm_cv)) mean(atm_cv$auc) else NA,
          if(!is.null(nonbrca_cv)) mean(nonbrca_cv$auc) else NA,
          mean(all_cv$auc)),
  AUC_SD = c(sd(brca_cv$auc),
             if(!is.null(atm_cv)) sd(atm_cv$auc) else NA,
             if(!is.null(nonbrca_cv)) sd(nonbrca_cv$auc) else NA,
             sd(all_cv$auc)),
  Sensitivity = c(mean(brca_cv$sensitivity),
                  if(!is.null(atm_cv)) mean(atm_cv$sensitivity) else NA,
                  if(!is.null(nonbrca_cv)) mean(nonbrca_cv$sensitivity) else NA,
                  mean(all_cv$sensitivity)),
  Specificity = c(mean(brca_cv$specificity),
                  if(!is.null(atm_cv)) mean(atm_cv$specificity) else NA,
                  if(!is.null(nonbrca_cv)) mean(nonbrca_cv$specificity) else NA,
                  mean(all_cv$specificity))
)

print(results_summary, na.print="N/A")
write.csv(results_summary, "results/pan_gene_results.csv", row.names=FALSE)
write.csv(importance_all, "results/feature_importance_pangene.csv", row.names=FALSE)

cat("\n✅ All results saved.\n")
