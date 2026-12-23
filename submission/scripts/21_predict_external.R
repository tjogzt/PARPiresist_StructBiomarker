#!/usr/bin/env Rscript
# Purpose: Predict SGE and temporal ClinVar validation variants with frozen six-feature BRCA model.
# Author: Research Team (refactor)
# Created: 2026-12-20
# Inputs: results/intermediate/dedup_v1/features_brca_dedup_v1.csv; enhance_004/sge_variants_features.csv; enhance_004/clinvar_new_variants_features.csv.
# Outputs: results/intermediate/enhance_004/sge_predictions.csv; clinvar_new_predictions.csv.
# Usage: Rscript scripts/21_predict_external.R --config config/config.yaml
# Refactor: 2026-12-22 English comments added; dense statements were reflowed by parse/deparse without semantic changes.
# Load only the packages required by this analysis step.
suppressMessages({
    library(xgboost)
    library(yaml)
})

# Resolve the script directory so the project root is independent of the caller current working directory.
argv_all <- commandArgs(trailingOnly = FALSE)

file_arg <- grep("^--file=", argv_all, value = TRUE)

root <- if (length(file_arg)) dirname(dirname(normalizePath(sub("^--file=", "", file_arg[1])))) else normalizePath(".")

argv <- commandArgs(trailingOnly = TRUE)

ci <- which(argv == "--config")

cfg_path <- if (length(ci) && length(argv) > ci[1]) argv[ci[1] + 1] else file.path(root, "config/config.yaml")

# Read all paths, cohort expectations, thresholds, seeds and model parameters from the centralized YAML configuration.
cfg <- yaml::read_yaml(cfg_path)

# Convert configured relative paths into absolute paths anchored at the submission root.
res_path <- function(x) if (grepl("^/", x)) x else file.path(root, x)

INT <- res_path(cfg$paths$intermediate_dir)

OUT <- file.path(INT, "enhance_004")

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

FEATS <- unlist(cfg$model$features$primary)

b <- read.csv(file.path(INT, "dedup_v1/features_brca_dedup_v1.csv"))

sge <- read.csv(file.path(OUT, "sge_variants_features.csv"))

cv <- read.csv(file.path(OUT, "clinvar_new_variants_features.csv"))

# Fail fast when input row counts or key columns do not match the expected canonical schema.
stopifnot(nrow(b) == as.integer(cfg$cohorts$expected_brca_unique_n), nrow(sge) == as.integer(cfg$cohorts$expected_sge_raw_unique_n), nrow(cv) == as.integer(cfg$cohorts$expected_temporal_clinvar_n), all(FEATS %in% names(b)), all(FEATS %in% names(sge)), all(FEATS %in% names(cv)), !anyNA(sge[, FEATS]), !anyNA(cv[, FEATS]))

params <- list(objective = cfg$model$xgboost$objective, eval_metric = cfg$model$xgboost$eval_metric, 
    max_depth = as.integer(cfg$model$xgboost$max_depth), eta = as.numeric(cfg$model$xgboost$eta), 
    subsample = as.numeric(cfg$model$xgboost$subsample), colsample_bytree = as.numeric(cfg$model$xgboost$colsample_bytree), 
    nthread = as.integer(cfg$model$xgboost$nthread))

# Set the configured random seed before the stochastic operation for reproducibility.
set.seed(as.integer(cfg$cv$primary_fit_seed))

m <- xgb.train(params, xgb.DMatrix(as.matrix(b[, FEATS]), label = b$Label), nrounds = as.integer(cfg$model$xgboost$nrounds), 
    verbose = 0)

thr <- as.numeric(cfg$thresholds$prediction)

hi <- as.numeric(cfg$thresholds$high_conf_positive)

lo <- as.numeric(cfg$thresholds$high_conf_negative)

for (pair in list(list(d = sge, name = "sge"), list(d = cv, name = "clinvar_new"))) {
    d <- pair$d
    d$pred_prob <- predict(m, xgb.DMatrix(as.matrix(d[, FEATS])))
    d$pred_class_0.5 <- ifelse(d$pred_prob > thr, "likely_pathogenic", "likely_benign")
    d$high_confidence <- ifelse(d$pred_prob > hi | d$pred_prob < lo, 1L, 0L)
    # Write a machine-readable CSV output under the directory declared in config.yaml.
    write.csv(d, file.path(OUT, paste0(pair$name, "_predictions.csv")), row.names = FALSE)
    cat(pair$name, "n=", nrow(d), " predicted>0.5=", sum(d$pred_prob > thr), " high_conf=", sum(d$high_confidence), 
        "\n")
}

