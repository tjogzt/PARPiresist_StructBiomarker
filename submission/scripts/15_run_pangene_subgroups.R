#!/usr/bin/env Rscript
# Purpose: ATM-only and pooled non-BRCA repeated CV breakdown (six/seven features) plus 797-model importance.
# Author: Research Team (refactor)
# Created: 2026-12-20
# Inputs: results/intermediate/dedup_v1/features_brca_dedup_v1.csv, features_pangene_dedup_v1.csv, cv_per_fold_all.csv, cv_summary_all.csv.
# Outputs: results/intermediate/dedup_v1_rerun/pangene_breakdown_*.csv, pangene797_six_feature_importance.csv.
# Usage: Rscript scripts/15_run_pangene_subgroups.R --config config/config.yaml
# Refactor: 2026-12-22 English comments added; dense statements were reflowed by parse/deparse without semantic changes.
# Load only the packages required by this analysis step.
suppressMessages({
    library(xgboost)
    library(pROC)
    library(PRROC)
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

# Set the configured random seed before the stochastic operation for reproducibility.
set.seed(as.integer(cfg$cv$aux_seed))

F6 <- unlist(cfg$model$features$primary)

F7 <- unlist(cfg$model$features$sensitivity)

SEEDS <- as.integer(unlist(cfg$cv$seeds))

NF <- as.integer(cfg$cv$n_folds)

NR <- as.integer(cfg$model$xgboost$nrounds)

thr <- as.numeric(cfg$thresholds$prediction)

xgb_params <- list(objective = cfg$model$xgboost$objective, eval_metric = cfg$model$xgboost$eval_metric, 
    max_depth = as.integer(cfg$model$xgboost$max_depth), eta = as.numeric(cfg$model$xgboost$eta), 
    subsample = as.numeric(cfg$model$xgboost$subsample), colsample_bytree = as.numeric(cfg$model$xgboost$colsample_bytree), 
    nthread = as.integer(cfg$model$xgboost$nthread))

# Group-aware cross-validation assignment: keep all variants at one amino-acid position in the same fold, stratified by position-level label.
make_fold <- function(d, seed) {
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

# Fit one model configuration for one seed and return fold-level, pooled and calibration metrics.
cv_once <- function(d, cols, seed) {
    fold <- make_fold(d, seed)
    y <- d$Label
    X <- as.matrix(d[, cols])
    res <- list()
    preds <- rep(NA_real_, nrow(d))
    for (k in 1:NF) {
        tr <- which(fold != k)
        te <- which(fold == k)
        m <- xgb.train(xgb_params, xgb.DMatrix(X[tr, ], label = y[tr]), nrounds = NR, verbose = 0)
        pr <- predict(m, xgb.DMatrix(X[te, ]))
        preds[te] <- pr
        yy <- y[te]
        aucv <- as.numeric(pROC::auc(pROC::roc(yy, pr, quiet = TRUE)))
        pr_auc <- PRROC::pr.curve(scores.class0 = pr[yy == 1], scores.class1 = pr[yy == 0], curve = FALSE)$auc.integral
        pc <- as.integer(pr > thr)
        sens <- sum(pc == 1 & yy == 1)/sum(yy == 1)
        spec <- sum(pc == 0 & yy == 0)/sum(yy == 0)
        res[[k]] <- data.frame(fold = k, auc = aucv, pr_auc = pr_auc, sensitivity = sens, specificity = spec, 
            balanced_acc = (sens + spec)/2, brier = mean((pr - yy)^2), accuracy = mean(pc == yy))
    }
    r <- bind_rows(res)
    r$seed <- seed
    r$pooled_auc <- as.numeric(pROC::auc(pROC::roc(y, preds, quiet = TRUE)))
    r$pooled_pr_auc <- PRROC::pr.curve(scores.class0 = preds[y == 1], scores.class1 = preds[y == 
        0], curve = FALSE)$auc.integral
    r
}

summarize <- function(d, cols, tag) {
    per <- do.call(rbind, lapply(SEEDS, function(s) {
        r <- cv_once(d, cols, s)
        r$model <- tag
        r
    }))
    ps <- per %>% group_by(model, seed) %>% summarise(auc = mean(auc), pr_auc = mean(pr_auc), sensitivity = mean(sensitivity), 
        specificity = mean(specificity), balanced_acc = mean(balanced_acc), brier = mean(brier), 
        accuracy = mean(accuracy), pooled_auc = first(pooled_auc), .groups = "drop")
    sm <- ps %>% summarise(across(c(auc, pr_auc, sensitivity, specificity, balanced_acc, brier, accuracy, 
        pooled_auc), list(mean = mean, sd = sd, lo = ~quantile(., CI_LO), hi = ~quantile(., CI_HI))))
    list(per = per, per_seed = ps, summary = sm)
}

b <- read.csv(file.path(INT, "dedup_v1/features_brca_dedup_v1.csv"))

p <- read.csv(file.path(INT, "dedup_v1/features_pangene_dedup_v1.csv"))

# Fail fast when input row counts or key columns do not match the expected canonical schema.
stopifnot(nrow(b) == as.integer(cfg$cohorts$expected_brca_unique_n), nrow(p) == as.integer(cfg$cohorts$expected_pangene_unique_n))

non <- p[!p$Gene %in% c("BRCA1", "BRCA2"), ]

atm <- p[p$Gene == "ATM", ]

stopifnot(nrow(non) == as.integer(cfg$cohorts$expected_nonbrca_unique_n), nrow(atm) == as.integer(cfg$cohorts$expected_atm_unique_n), sum(atm$Label) == as.integer(cfg$cohorts$expected_atm_pathogenic_n))

sets <- list(`ATM only` = atm, `Pooled non-BRCA (8 genes)` = non)

out <- list()

per_all <- list()

for (nm in names(sets)) for (tag in c("six", "seven")) {
    cols <- if (tag == "six") 
        F6
    else F7
    label <- paste0(ifelse(nm == "ATM only", "atm99", "nonbrca167"), "_", tag)
    x <- summarize(sets[[nm]], cols, label)
    out[[label]] <- x$summary
    per_all[[label]] <- x$per
}

s_all <- read.csv(file.path(OUT, "cv_summary_all.csv"))

keep <- s_all[s_all$model %in% c("brca630_six", "brca630_seven", "pangene797_six", "pangene797_seven"), 
    ]

sub_s <- do.call(rbind, out)

sub_s$model <- rownames(sub_s)

mk <- function(df) data.frame(model = df$model, n = NA, auc_mean = df$auc_mean, auc_sd = df$auc_sd, 
    auc_lo = df$auc_lo, auc_hi = df$auc_hi, pr_auc_mean = df$pr_auc_mean, pr_auc_sd = df$pr_auc_sd, 
    sensitivity_mean = df$sensitivity_mean, sensitivity_sd = df$sensitivity_sd, specificity_mean = df$specificity_mean, 
    specificity_sd = df$specificity_sd, balanced_acc_mean = df$balanced_acc_mean, balanced_acc_sd = df$balanced_acc_sd, 
    brier_mean = df$brier_mean, brier_sd = df$brier_sd, accuracy_mean = df$accuracy_mean, accuracy_sd = df$accuracy_sd, 
    stringsAsFactors = FALSE)

all_sum <- rbind(mk(keep), mk(sub_s))

all_sum$n[grepl("brca630", all_sum$model)] <- as.integer(cfg$cohorts$expected_brca_unique_n)

all_sum$n[grepl("pangene797", all_sum$model)] <- as.integer(cfg$cohorts$expected_pangene_unique_n)

all_sum$n[grepl("atm99", all_sum$model)] <- 99

all_sum$n[grepl("nonbrca167", all_sum$model)] <- as.integer(cfg$cohorts$expected_nonbrca_unique_n)

# Write a machine-readable CSV output under the directory declared in config.yaml.
write.csv(all_sum, file.path(OUT, "pangene_breakdown_summary.csv"), row.names = FALSE)

perfold <- rbind(do.call(rbind, per_all), read.csv(file.path(OUT, "cv_per_fold_all.csv")) %>% filter(model %in% 
    c("brca630_six", "brca630_seven", "pangene797_six", "pangene797_seven")))

write.csv(perfold, file.path(OUT, "pangene_breakdown_per_fold.csv"), row.names = FALSE)

seedmean <- perfold %>% group_by(model, seed) %>% summarise(auc = mean(auc), sensitivity = mean(sensitivity), 
    specificity = mean(specificity), brier = mean(brier), .groups = "drop")

write.csv(seedmean, file.path(OUT, "pangene_breakdown_seed_means.csv"), row.names = FALSE)

set.seed(as.integer(cfg$cv$primary_fit_seed))

m6 <- xgb.train(xgb_params, xgb.DMatrix(as.matrix(p[, F6]), label = p$Label), nrounds = NR, verbose = 0)

imp6 <- xgb.importance(feature_names = F6, model = m6)

imp6$Gain_pct <- imp6$Gain * 100

write.csv(imp6, file.path(OUT, "pangene797_six_feature_importance.csv"), row.names = FALSE)

cat("pan-gene subgroup outputs complete\n")

