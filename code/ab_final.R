## ============================================================
## A+B Combined: Pan-Gene XGBoost + VUS Prediction (simplified)
## ============================================================
library(xgboost)
library(pROC)

setwd("~/jcode/PARPiresist_StructBiomarker")

# Load data
raw <- read.csv("data/processed/features_pangene.csv")
feature_cols <- c("BLOSUM62", "Grantham", "Combined_score", "Domain_importance",
                   "In_functional_domain", "Is_PPI_interface", "Review_score")

# Convert to numeric matrix
for(col in feature_cols) raw[[col]] <- as.numeric(raw[[col]])
raw <- raw[complete.cases(raw[, c(feature_cols, "Label")]), ]
cat(sprintf("Total: %d variants\n", nrow(raw)))

# === CV Function ===
xgb_params <- list(objective="binary:logistic", eval_metric="auc",
                   max_depth=4, eta=0.05, subsample=0.8, colsample_bytree=0.8, nthread=2)

run_cv <- function(df, label_vec, nrounds=200, k=5, seed=42) {
  set.seed(seed)
  n <- nrow(df)
  folds <- sample(rep(1:k, length.out=n))
  res <- matrix(NA, k, 3, dimnames=list(1:k, c("AUC","Sens","Spec")))
  
  for(fi in 1:k) {
    te <- which(folds == fi); tr <- which(folds != fi)
    dtrain <- xgb.DMatrix(df[tr,], label=label_vec[tr])
    dtest  <- xgb.DMatrix(df[te,], label=label_vec[te])
    
    m <- xgb.train(xgb_params, dtrain, nrounds=nrounds,
                   watchlist=list(test=dtest), early_stopping_rounds=20, verbose=0)
    prob <- predict(m, dtest)
    pred <- ifelse(prob > 0.5, 1, 0)
    roc_obj <- roc(label_vec[te], prob, quiet=TRUE)
    res[fi, "AUC"] <- auc(roc_obj)
    res[fi, "Sens"] <- mean(pred[label_vec[te]==1] == 1)
    res[fi, "Spec"] <- mean(pred[label_vec[te]==0] == 0)
  }
  res
}

# === A1: BRCA-only ===
cat("\n=== A1: BRCA-only ===\n")
brca <- raw[raw$Gene %in% c("BRCA1","BRCA2"), ]
X_brca <- as.matrix(brca[, feature_cols])
y_brca <- brca$Label
cat(sprintf("N=%d (P=%d, B=%d)\n", nrow(X_brca), sum(y_brca==1), sum(y_brca==0)))
cv1 <- run_cv(X_brca, y_brca)
cat(sprintf("AUC: %.3f ± %.3f, Sens: %.3f, Spec: %.3f\n",
    mean(cv1[,"AUC"]), sd(cv1[,"AUC"]), mean(cv1[,"Sens"]), mean(cv1[,"Spec"])))

# === A2: ATM-only ===
cat("\n=== A2: ATM-only ===\n")
atm <- raw[raw$Gene == "ATM", ]
if(nrow(atm) >= 20) {
  X_atm <- as.matrix(atm[, feature_cols]); y_atm <- atm$Label
  cat(sprintf("N=%d (P=%d, B=%d)\n", nrow(X_atm), sum(y_atm==1), sum(y_atm==0)))
  cv2 <- run_cv(X_atm, y_atm)
  cat(sprintf("AUC: %.3f ± %.3f, Sens: %.3f, Spec: %.3f\n",
      mean(cv2[,"AUC"]), sd(cv2[,"AUC"]), mean(cv2[,"Sens"]), mean(cv2[,"Spec"])))
} else { cv2 <- NULL; cat("Insufficient samples\n") }

# === A3: Pooled non-BRCA ===
cat("\n=== A3: Pooled non-BRCA HRD genes ===\n")
nonbrca <- raw[!raw$Gene %in% c("BRCA1","BRCA2"), ]
if(nrow(nonbrca) >= 30) {
  X_nb <- as.matrix(nonbrca[, feature_cols]); y_nb <- nonbrca$Label
  cat(sprintf("N=%d (P=%d, B=%d), genes: %s\n", nrow(X_nb), sum(y_nb==1), sum(y_nb==0),
      paste(unique(nonbrca$Gene), collapse=",")))
  cv3 <- run_cv(X_nb, y_nb)
  cat(sprintf("AUC: %.3f ± %.3f, Sens: %.3f, Spec: %.3f\n",
      mean(cv3[,"AUC"]), sd(cv3[,"AUC"]), mean(cv3[,"Sens"]), mean(cv3[,"Spec"])))
} else { cv3 <- NULL; cat("Insufficient samples\n") }

# === A4: All genes combined ===
cat("\n=== A4: All genes combined ===\n")
X_all <- as.matrix(raw[, feature_cols]); y_all <- raw$Label
cat(sprintf("N=%d (P=%d, B=%d)\n", nrow(X_all), sum(y_all==1), sum(y_all==0)))
cv4 <- run_cv(X_all, y_all)
cat(sprintf("AUC: %.3f ± %.3f, Sens: %.3f, Spec: %.3f\n",
    mean(cv4[,"AUC"]), sd(cv4[,"AUC"]), mean(cv4[,"Sens"]), mean(cv4[,"Spec"])))

# === Train final model on ALL genes for feature importance + VUS prediction ===
set.seed(49)
dall <- xgb.DMatrix(X_all, label=y_all)
model_all <- xgb.train(xgb_params, dall, nrounds=100, verbose=0)
imp <- xgb.importance(feature_names=feature_cols, model=model_all)
cat("\n=== Feature Importance (Pan-Gene) ===\n")
print(imp)

# === PART B: VUS Prediction ===
cat("\n========================================\n")
cat("PART B: VUS Reclassification Prediction\n")
cat("========================================\n")

vus_file <- "data/processed/brca_vus_with_features.csv"
if(file.exists(vus_file)) {
  vus_raw <- read.csv(vus_file)
  for(col in feature_cols) if(col %in% names(vus_raw)) vus_raw[[col]] <- as.numeric(vus_raw[[col]])
  vus_ok <- vus_raw[complete.cases(vus_raw[, feature_cols]), ]
  cat(sprintf("VUS with complete features: %d / %d\n", nrow(vus_ok), nrow(vus_raw)))
  
  X_vus <- as.matrix(vus_ok[, feature_cols])
  prob <- predict(model_all, xgb.DMatrix(X_vus))
  vus_ok$Pred_Prob <- prob
  vus_ok$Pred_Class <- ifelse(prob > 0.5, "Likely_Pathogenic", "Likely_Benign")
  
  cat(sprintf("\nPredicted Pathogenic (>0.5): %d (%.1f%%)\n",
      sum(prob>0.5), 100*sum(prob>0.5)/length(prob)))
  cat(sprintf("Predicted Benign (<0.5):    %d (%.1f%%)\n",
      sum(prob<=0.5), 100*sum(prob<=0.5)/length(prob)))
  cat(sprintf("High-confidence (>0.8 or <0.2): %d (%.1f%%)\n",
      sum(prob>0.8 | prob<0.2), 100*sum(prob>0.8 | prob<0.2)/length(prob)))
  
  # Top predictions
  cat("\n=== Top 15 VUS Most Likely Pathogenic ===\n")
  top_p <- vus_ok[order(-prob), ][1:min(15, nrow(vus_ok)), ]
  for(i in 1:nrow(top_p)) {
    cat(sprintf("%2d. %s %s: prob=%.3f BLOSUM=%.0f Gran=%d Dom=%s\n",
        i, top_p$Gene[i], top_p$AA_Change[i], top_p$Pred_Prob[i],
        top_p$BLOSUM62[i], as.integer(top_p$Grantham[i]), top_p$Domain[i]))
  }
  
  cat("\n=== Top 15 VUS Most Likely Benign ===\n")
  top_b <- vus_ok[order(prob), ][1:min(15, nrow(vus_ok)), ]
  for(i in 1:nrow(top_b)) {
    cat(sprintf("%2d. %s %s: prob=%.3f BLOSUM=%.0f Gran=%d Dom=%s\n",
        i, top_b$Gene[i], top_b$AA_Change[i], top_b$Pred_Prob[i],
        top_b$BLOSUM62[i], as.integer(top_b$Grantham[i]), top_b$Domain[i]))
  }
  
  write.csv(vus_ok, "results/vus_predictions_final.csv", row.names=FALSE)
  cat(sprintf("\n✅ Saved %d VUS predictions\n", nrow(vus_ok)))
}

# === Summary Table ===
cat("\n========================================\nFINAL PERFORMANCE SUMMARY\n========================================\n\n")
tbl <- data.frame(
  Model = c("BRCA1/2 only", "ATM only", "Pooled non-BRCA", "All genes combined"),
  N = c(nrow(X_brca), if(!is.null(cv2)) nrow(X_atm) else NA,
        if(!is.null(cv3)) nrow(X_nb) else NA, nrow(X_all)),
  AUC = c(sprintf("%.3f±%.3f", mean(cv1[,"AUC"]), sd(cv1[,"AUC"])),
          if(!is.null(cv2)) sprintf("%.3f±%.3f", mean(cv2[,"AUC"]), sd(cv2[,"AUC"])) else "N/A",
          if(!is.null(cv3)) sprintf("%.3f±%.3f", mean(cv3[,"AUC"]), sd(cv3[,"AUC"])) else "N/A",
          sprintf("%.3f±%.3f", mean(cv4[,"AUC"]), sd(cv4[,"AUC"]))),
  Sens = c(round(mean(cv1[,"Sens"]),3),
           if(!is.null(cv2)) round(mean(cv2[,"Sens"]),3) else NA,
           if(!is.null(cv3)) round(mean(cv3[,"Sens"]),3) else NA,
           round(mean(cv4[,"Sens"]),3)),
  Spec = c(round(mean(cv1[,"Spec"]),3),
           if(!is.null(cv2)) round(mean(cv2[,"Spec"]),3) else NA,
           if(!is.null(cv3)) round(mean(cv3[,"Spec"]),3) else NA,
           round(mean(cv4[,"Spec"]),3))
)
print(tbl, na.print="N/A")
write.csv(tbl, "results/pan_gene_final_summary.csv", row.names=FALSE)
write.csv(imp, "results/feature_importance_pangene.csv", row.names=FALSE)
cat("\n✅ Results saved.\n")
