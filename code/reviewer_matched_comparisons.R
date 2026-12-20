## ============================================================
## Reviewer-requested matched-cohort comparisons (R1-M4/R3-M2)
## 1) XGBoost on the SAME 172-variant dataset (vs DDG logistic)
## 2) XGBoost on the 633 AlphaMissense-matched subset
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

# ---------- 1. 172-variant dataset: XGBoost vs DDG logistic ----------
# Load the 172 variant foldx input
f172 <- read.csv("structural_biomarker/foldx/cleaned_missense_variants.csv", stringsAsFactors = FALSE)
cat("=== 172 dataset ===\n")
cat(sprintf("N=%d\n", nrow(f172)))

# Check available features in the 172 set
cat("Columns:", paste(names(f172), collapse = ", "), "\n")

# Build a feature matrix for the 172 set using the same feature definitions
# Need BLOSUM62/Grantham - check if present
if (!all(c("BLOSUM62", "Grantham") %in% names(f172))) {
  cat("BLOSUM62/Grantham not in 172 file, attempting merge from features_scored\n")
  fs <- read.csv("data/processed/features_scored.csv", stringsAsFactors = FALSE)
  f172$key <- paste(f172$Gene, f172$Position, f172$Ref_AA, f172$Mut_AA, sep = ":")
  fs$key <- paste(fs$Gene, fs$Position, fs$Ref_AA, fs$Alt_AA, sep = ":")
  merged <- merge(f172, fs[, c("key", feature_cols)], by = "key", all.x = TRUE)
  cat(sprintf("Merged rows: %d, with features: %d\n", nrow(merged), sum(complete.cases(merged[, feature_cols]))))
}
EOF_MARKER_PLACEHOLDER
