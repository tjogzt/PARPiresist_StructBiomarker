#!/usr/bin/env Rscript
# Purpose: Feature-group ablation on dedup 630 (30 seeds, position-grouped 5-fold CV).
# Author: Research Team (refactor)
# Created: 2026-12-20
# Inputs: results/intermediate/dedup_v1/features_brca_dedup_v1.csv.
# Outputs: results/intermediate/dedup_v1_rerun/ablation_630.csv.
# Usage: Rscript scripts/16_run_feature_ablation.R --config config/config.yaml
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

# Derive confidence quantiles from the configured two-sided coverage level.
CI_LO <- (1 - as.numeric(cfg$bootstrap$ci))/2

CI_HI <- 1 - CI_LO

# Convert configured relative paths into absolute paths anchored at the submission root.
res_path <- function(x) if (grepl("^/", x)) x else file.path(root, x)

INT <- res_path(cfg$paths$intermediate_dir)

OUT <- file.path(INT, "dedup_v1_rerun")

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

b <- read.csv(file.path(INT, "dedup_v1/features_brca_dedup_v1.csv"))

SEEDS <- as.integer(unlist(cfg$cv$seeds))

NF <- as.integer(cfg$cv$n_folds)

NR <- as.integer(cfg$model$xgboost$nrounds)

xgb_params <- list(objective = cfg$model$xgboost$objective, eval_metric = cfg$model$xgboost$eval_metric, 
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
    gf <- rep(NA, length(groups))
    for (l in sort(unique(lab))) {
        gi <- which(lab == l)
        gi <- gi[sample(length(gi))]
        gf[gi] <- rep(1:NF, length.out = length(gi))
    }
    names(gf) <- groups
    gf[pos]
}

cv_auc <- function(d, cols, seed) {
    fold <- make_fold(d, seed)
    X <- as.matrix(d[, cols])
    y <- d$Label
    r <- c()
    for (k in 1:NF) {
        tr <- which(fold != k)
        te <- which(fold == k)
        m <- xgb.train(xgb_params, xgb.DMatrix(X[tr, ], label = y[tr]), nrounds = NR, verbose = 0)
        pr <- predict(m, xgb.DMatrix(X[te, ]))
        r <- c(r, as.numeric(pROC::auc(pROC::roc(y[te], pr, quiet = TRUE))))
    }
    mean(r)
}

models <- lapply(cfg$model$ablation$models, unlist)

out <- data.frame()

for (nm in names(models)) {
    aucs <- sapply(SEEDS, function(s) cv_auc(b, models[[nm]], s))
    out <- rbind(out, data.frame(model = nm, n_features = length(models[[nm]]), auc_mean = mean(aucs), 
        auc_sd = sd(aucs), auc_lo = quantile(aucs, CI_LO), auc_hi = quantile(aucs, CI_HI)))
}

# Write a machine-readable CSV output under the directory declared in config.yaml.
write.csv(out, file.path(OUT, "ablation_630.csv"), row.names = FALSE)

# Draw the assembled figure.
print(out)

