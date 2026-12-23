#!/usr/bin/env Rscript
# Purpose: Build Figure 4 source data: seed-49 OOF predictions, feature importance, seed AUCs.
# Author: Research Team (refactor)
# Created: 2026-12-20
# Inputs: results/intermediate/dedup_v1/features_brca_dedup_v1.csv; dedup_v1_rerun/cv_per_fold_all.csv.
# Outputs: results/intermediate/dedup_v1_rerun/{brca630_six_oof_seed49.csv,brca630_six_feature_importance.csv,brca630_six_seed_auc.csv}.
# Usage: Rscript scripts/31_make_figure4_sources.R --config config/config.yaml
# Refactor: 2026-12-22 English comments added; dense statements were reflowed by parse/deparse without semantic changes.
# Load only the packages required by this analysis step.
suppressMessages({
    library(xgboost)
    library(pROC)
    library(dplyr)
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

OUT <- file.path(INT, "dedup_v1_rerun")

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

b <- read.csv(file.path(INT, "dedup_v1/features_brca_dedup_v1.csv"))

F6 <- unlist(cfg$model$features$primary)

# Fail fast when input row counts or key columns do not match the expected canonical schema.
stopifnot(nrow(b) == as.integer(cfg$cohorts$expected_brca_unique_n), all(complete.cases(b[, F6])), !anyDuplicated(paste(b$Gene, b$Position, 
    b$AA_Change)))

NF <- as.integer(cfg$cv$n_folds)

NR <- as.integer(cfg$model$xgboost$nrounds)

xgbp <- list(objective = cfg$model$xgboost$objective, eval_metric = cfg$model$xgboost$eval_metric, 
    max_depth = as.integer(cfg$model$xgboost$max_depth), eta = as.numeric(cfg$model$xgboost$eta), 
    subsample = as.numeric(cfg$model$xgboost$subsample), colsample_bytree = as.numeric(cfg$model$xgboost$colsample_bytree), 
    nthread = as.integer(cfg$model$xgboost$nthread))

# Group-aware cross-validation assignment: keep all variants at one amino-acid position in the same fold, stratified by position-level label.
make_fold <- function(d, seed) {
    # Set the configured random seed before the stochastic operation for reproducibility.
    set.seed(seed)
    pos <- paste(d$Gene, d$Position, sep = ":")
    groups <- unique(pos)
    lab <- sapply(groups, function(p) round(mean(d$Label[pos == p])))
    gf <- rep(NA_integer_, length(groups))
    for (l in sort(unique(lab))) {
        gi <- which(lab == l)
        gi <- gi[sample(length(gi))]
        gf[gi] <- rep(1:NF, length.out = length(gi))
    }
    names(gf) <- groups
    gf[pos]
}

seed0 <- as.integer(cfg$cv$primary_fit_seed)

set.seed(seed0)

fold <- make_fold(b, seed0)

X <- as.matrix(b[, F6])

y <- b$Label

pred <- rep(NA_real_, nrow(b))

for (k in 1:NF) {
    tr <- which(fold != k)
    te <- which(fold == k)
    m <- xgb.train(xgbp, xgb.DMatrix(X[tr, ], label = y[tr]), nrounds = NR, verbose = 0)
    pred[te] <- predict(m, xgb.DMatrix(X[te, ]))
}

out <- data.frame(Gene = b$Gene, Position = b$Position, AA_Change = b$AA_Change, Label = y, oof_prob = pred, 
    fold = fold)

# Write a machine-readable CSV output under the directory declared in config.yaml.
write.csv(out, file.path(OUT, "brca630_six_oof_seed49.csv"), row.names = FALSE)

set.seed(seed0)

full <- xgb.train(xgbp, xgb.DMatrix(X, label = y), nrounds = NR, verbose = 0)

imp <- xgb.importance(feature_names = F6, model = full)

imp$Gain_pct <- imp$Gain * 100

write.csv(imp, file.path(OUT, "brca630_six_feature_importance.csv"), row.names = FALSE)

pf <- read.csv(file.path(OUT, "cv_per_fold_all.csv")) %>% filter(model == "brca630_six")

seed_auc <- pf %>% group_by(seed) %>% summarise(auc = mean(auc), .groups = "drop")

write.csv(seed_auc, file.path(OUT, "brca630_six_seed_auc.csv"), row.names = FALSE)

cat("seed49 OOF AUC", round(as.numeric(auc(roc(y, pred, quiet = TRUE))), 4), "seed mean AUC", round(mean(seed_auc$auc), 
    4), "sd", round(sd(seed_auc$auc), 4), "\n")

