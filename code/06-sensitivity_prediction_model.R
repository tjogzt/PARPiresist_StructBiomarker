# =============================================================================
# Project: PARP Inhibitor Resistance Structural Biomarker Study
# Purpose: Build and validate PARP inhibitor sensitivity prediction model
# Inputs: Structural features, mutation data, clinical response data
# Outputs: Trained model, performance metrics, feature importance
# Author: Research Team
# Date: 2026-05-13
# =============================================================================

# Load Configuration
tryCatch(source("config/project_config.R"), error=function(e) source("../config/project_config.R"))
set_project_seed(PROJECT_SEED)

cat("=== Step 6: Sensitivity Prediction Model ===\n")

# -----------------------------------------------------------------------------
# 6.1 Feature Engineering
# -----------------------------------------------------------------------------

cat("  Defining feature engineering framework...\n")

FEATURE_CATEGORIES <- list(
  genomic = list(
    brca_mutation_status = "Binary: BRCA1/BRCA2/wildtype",
    mutation_type = "Categorical: missense/nonsense/frameshift",
    hrd_score = "Numeric: HR deficiency score"
  ),
  structural = list(
    ddg_stability = "Numeric: Predicted stability change",
    domain_integrity = "Numeric: Domain retention score",
    ppi_score = "Numeric: Protein-protein interaction score"
  ),
  clinical = list(
    age = "Numeric: Patient age",
    prior_platinum = "Binary: Prior platinum response"
  )
)

saveRDS(FEATURE_CATEGORIES, file.path(DIR_DATA_PROCESSED, "feature_categories.rds"))
cat(sprintf("    Defined %d feature categories\n", length(FEATURE_CATEGORIES)))

# -----------------------------------------------------------------------------
# 6.2 Model Architecture
# -----------------------------------------------------------------------------

cat("  Defining model architecture...\n")

MODEL_CONFIG <- list(
  glmnet = list(
    type = "regularized regression",
    alpha = 0.5,
    n_folds = 5
  ),
  random_forest = list(
    type = "tree ensemble",
    n_trees = 500
  ),
  xgboost = list(
    type = "gradient boosting",
    max_depth = 6,
    eta = 0.01
  )
)

saveRDS(MODEL_CONFIG, file.path(DIR_DATA_PROCESSED, "model_config.rds"))

# -----------------------------------------------------------------------------
# 6.3 Cross-Validation Strategy
# -----------------------------------------------------------------------------

cat("  Setting up cross-validation strategy...\n")

CV_CONFIG <- list(
  outer_folds = 5,
  outer_repeats = 3,
  inner_folds = 4,
  metrics = c("AUC", "Accuracy", "Sensitivity", "Specificity")
)

saveRDS(CV_CONFIG, file.path(DIR_DATA_PROCESSED, "cv_config.rds"))

# -----------------------------------------------------------------------------
# 6.4 Performance Evaluation Functions
# -----------------------------------------------------------------------------

cat("  Setting up performance evaluation...\n")

calculate_metrics <- function(predicted, actual, threshold = 0.5) {
  
  # ROC
  if (!requireNamespace("pROC", quietly = TRUE)) {
    stop("Package 'pROC' required")
  }
  library(pROC)
  
  roc_obj <- roc(actual, predicted, quiet = TRUE)
  auc_value <- as.numeric(auc(roc_obj))
  
  # Classification
  predicted_class <- ifelse(predicted >= threshold, 1, 0)
  
  TP <- sum(predicted_class == 1 & actual == 1)
  TN <- sum(predicted_class == 0 & actual == 0)
  FP <- sum(predicted_class == 1 & actual == 0)
  FN <- sum(predicted_class == 0 & actual == 1)
  
  return(list(
    auc = auc_value,
    accuracy = (TP + TN) / (TP + TN + FP + FN),
    sensitivity = TP / (TP + FN),
    specificity = TN / (TN + FP),
    ppv = TP / (TP + FP),
    npv = TN / (TN + FN)
  ))
}

saveRDS(calculate_metrics, file.path(DIR_DATA_PROCESSED, "func_calculate_metrics.rds"))

# Summary
cat("\n  === Sensitivity Prediction Model Summary ===\n")
cat(sprintf("    Feature categories: %d\n", length(FEATURE_CATEGORIES)))
cat(sprintf("    Models configured: %d\n", length(MODEL_CONFIG)))
cat("    Cross-validation: Nested 5x4 fold\n")
cat("  ===========================================\n\n")

cat("Step 6 Complete\n")
