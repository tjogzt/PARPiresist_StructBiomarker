#!/usr/bin/env Rscript
# Purpose: Generate 30-seed out-of-fold predictions for dedup630 primary six-feature model.
# Author: Research Team (refactor)
# Created: 2026-12-20
# Inputs: results/intermediate/dedup_v1/features_brca_dedup_v1.csv.
# Outputs: results/intermediate/enhance_004/oof_predictions_per_seed.csv; oof_seed_mean_predictions.csv.
# Usage: Rscript scripts/23_generate_oof_predictions.R --config config/config.yaml
# Refactor: 2026-12-22 English comments added; dense statements were reflowed by parse/deparse without semantic changes.
# Load only the packages required by this analysis step.
suppressMessages({
    library(xgboost)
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

OUT <- file.path(INT, "enhance_004")

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

FEATS <- unlist(cfg$model$features$primary)

SEEDS <- as.integer(unlist(cfg$cv$seeds))

NF <- as.integer(cfg$cv$n_folds)

NR <- as.integer(cfg$model$xgboost$nrounds)

d <- read.csv(file.path(INT, "dedup_v1/features_brca_dedup_v1.csv"))

# Fail fast when input row counts or key columns do not match the expected canonical schema.
stopifnot(nrow(d) == as.integer(cfg$cohorts$expected_brca_unique_n))

# Group-aware cross-validation assignment: keep all variants at one amino-acid position in the same fold, stratified by position-level label.
make_fold <- function(d, seed) {
    # Set the configured random seed before the stochastic operation for reproducibility.
    set.seed(seed)
    pos <- paste(d$Gene, d$Position, sep = ":")
    groups <- unique(pos)
    lab <- sapply(groups, function(p) round(mean(d$Label[pos == p])))
    gf <- rep(NA, length(groups))
    for (l in sort(unique(lab))) {
        gi <- which(lab == l)
        gi <- gi[sample(length(gi))]
        gf[gi] <- rep(1:NF, length.out = length(gi))
    }
    names(gf) <- groups
    gf[pos]
}

params <- list(objective = cfg$model$xgboost$objective, eval_metric = cfg$model$xgboost$eval_metric, 
    max_depth = as.integer(cfg$model$xgboost$max_depth), eta = as.numeric(cfg$model$xgboost$eta), 
    subsample = as.numeric(cfg$model$xgboost$subsample), colsample_bytree = as.numeric(cfg$model$xgboost$colsample_bytree), 
    nthread = as.integer(cfg$model$xgboost$nthread))

X <- as.matrix(d[, FEATS])

y <- d$Label

all <- list()

for (s in SEEDS) {
    fold <- make_fold(d, s)
    pred <- rep(NA_real_, nrow(d))
    for (k in 1:NF) {
        tr <- which(fold != k)
        te <- which(fold == k)
        m <- xgb.train(params, xgb.DMatrix(X[tr, ], label = y[tr]), nrounds = NR, verbose = 0)
        pred[te] <- predict(m, xgb.DMatrix(X[te, ]))
    }
    all[[as.character(s)]] <- data.frame(Gene = d$Gene, Position = d$Position, AA_Change = d$AA_Change, 
        Label = d$Label, Domain = d$Domain, seed = s, fold = fold, pred_prob = pred)
}

per <- bind_rows(all)

# Write a machine-readable CSV output under the directory declared in config.yaml.
write.csv(per, file.path(OUT, "oof_predictions_per_seed.csv"), row.names = FALSE)

meanpred <- per %>% group_by(Gene, Position, AA_Change, Label, Domain) %>% summarise(n_seeds = n(), 
    seed_mean_prob = mean(pred_prob), seed_sd_prob = sd(pred_prob), .groups = "drop")

write.csv(meanpred, file.path(OUT, "oof_seed_mean_predictions.csv"), row.names = FALSE)

cat("wrote OOF:", nrow(per), "rows;", nrow(meanpred), "unique variants\n")

