#!/usr/bin/env Rscript
# Purpose: Repeated position-grouped 5-fold CV (30 seeds) for 630 BRCA, 797 pan-gene and 621 matched-AM cohorts.
# Author: Research Team (refactor)
# Created: 2026-12-20
# Inputs: results/intermediate/dedup_v1/{features_brca_dedup_v1,features_pangene_dedup_v1}.csv; features_with_am.csv.
# Outputs: results/intermediate/dedup_v1_rerun/cv_{per_fold_all,summary_all}.csv, alphamissense_matched621.csv, paired_diff_*.csv.
# Usage: Rscript scripts/14_run_primary_cv.R --config config/config.yaml
# Refactor: 2026-12-22 English comments added; dense statements were reflowed by parse/deparse without semantic changes.
# Load only the packages required by this analysis step.
suppressMessages({
    library(xgboost)
    library(pROC)
    library(PRROC)
    library(caret)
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

FEATS6 <- unlist(cfg$model$features$primary)

FEATS7 <- unlist(cfg$model$features$sensitivity)

SEEDS <- as.integer(unlist(cfg$cv$seeds))

NF <- as.integer(cfg$cv$n_folds)

NR <- as.integer(cfg$model$xgboost$nrounds)

xgb_params <- list(objective = cfg$model$xgboost$objective, eval_metric = cfg$model$xgboost$eval_metric, 
    max_depth = as.integer(cfg$model$xgboost$max_depth), eta = as.numeric(cfg$model$xgboost$eta), 
    subsample = as.numeric(cfg$model$xgboost$subsample), colsample_bytree = as.numeric(cfg$model$xgboost$colsample_bytree), 
    nthread = as.integer(cfg$model$xgboost$nthread))

threshold <- as.numeric(cfg$thresholds$prediction)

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

# Fit one model configuration for one seed and return fold-level, pooled and calibration metrics.
cv_once <- function(d, cols, seed, nrounds = NR) {
    fold <- make_fold(d, seed)
    X <- as.matrix(d[, cols])
    y <- d$Label
    res <- list()
    preds <- rep(NA_real_, nrow(d))
    for (k in 1:NF) {
        tr <- which(fold != k)
        te <- which(fold == k)
        m <- xgb.train(xgb_params, xgb.DMatrix(X[tr, ], label = y[tr]), nrounds = nrounds, verbose = 0)
        pr <- predict(m, xgb.DMatrix(X[te, ]))
        preds[te] <- pr
        yy <- y[te]
        au <- as.numeric(pROC::auc(pROC::roc(yy, pr, quiet = TRUE)))
        pr_auc <- PRROC::pr.curve(scores.class0 = pr[yy == 1], scores.class1 = pr[yy == 0], curve = FALSE)$auc.integral
        pc <- as.integer(pr > threshold)
        sens <- sum(pc == 1 & yy == 1)/sum(yy == 1)
        spec <- sum(pc == 0 & yy == 0)/sum(yy == 0)
        res[[k]] <- data.frame(fold = k, auc = au, pr_auc = pr_auc, sensitivity = sens, specificity = spec, 
            balanced_acc = (sens + spec)/2, brier = mean((pr - yy)^2), accuracy = mean(pc == yy))
    }
    r <- bind_rows(res)
    r$seed <- seed
    r$pooled_auc <- as.numeric(pROC::auc(pROC::roc(y, preds, quiet = TRUE)))
    r$pooled_pr_auc <- PRROC::pr.curve(scores.class0 = preds[y == 1], scores.class1 = preds[y == 
        0], curve = FALSE)$auc.integral
    r
}

# Aggregate fold and seed metrics and report mean, standard deviation and empirical quantile intervals.
summarize_seeds <- function(d, cols, seeds, tag) {
    per <- list()
    for (s in seeds) {
        r <- cv_once(d, cols, s)
        r$model <- tag
        per[[as.character(s)]] <- r
    }
    per <- bind_rows(per)
    per_seed <- per %>% group_by(model, seed) %>% summarise(auc = mean(auc), pr_auc = mean(pr_auc), 
        sensitivity = mean(sensitivity), specificity = mean(specificity), balanced_acc = mean(balanced_acc), 
        brier = mean(brier), accuracy = mean(accuracy), pooled_auc = first(pooled_auc), .groups = "drop")
    sm <- per_seed %>% summarise(across(c(auc, pr_auc, sensitivity, specificity, balanced_acc, brier, 
        accuracy, pooled_auc), list(mean = mean, sd = sd, lo = ~quantile(., CI_LO), hi = ~quantile(., 
        CI_HI))))
    list(per_fold = per, per_seed = per_seed, summary = sm)
}

b <- read.csv(file.path(INT, "dedup_v1/features_brca_dedup_v1.csv"))

p <- read.csv(file.path(INT, "dedup_v1/features_pangene_dedup_v1.csv"))

am <- read.csv(file.path(INT, "processed/features_with_am.csv"))[, c("Gene", "AA_Change", "am_score")]

am <- am[!duplicated(paste(am$Gene, am$AA_Change)), ]

m <- merge(b, am, by = c("Gene", "AA_Change"), all.x = TRUE)

matched <- m[!is.na(m$am_score), ]

cat("630:", nrow(b), " 797:", nrow(p), " matched AM:", nrow(matched), "\n")

if (nrow(b) != as.integer(cfg$cohorts$expected_brca_unique_n) || nrow(p) != as.integer(cfg$cohorts$expected_pangene_unique_n) || nrow(matched) != as.integer(cfg$cohorts$expected_am_matched_unique_n)) stop("ERROR: cohort size mismatch")

all_per_fold <- list()

all_summary <- list()

run <- function(d, cols, tag, seeds = SEEDS) {
    cat("running", tag, "n=", nrow(d), "...\n")
    flush.console()
    x <- summarize_seeds(d, cols, seeds, tag)
    x$per_fold$model <- tag
    all_per_fold[[tag]] <<- x$per_fold
    all_summary[[tag]] <<- x$summary %>% mutate(model = tag, .before = 1)
    cat(sprintf("  %s: AUC %.4f (mean over seeds)\n", tag, x$summary$auc_mean))
    flush.console()
    x
}

run(b, FEATS6, "brca630_six")

run(b, FEATS7, "brca630_seven")

run(p, FEATS6, "pangene797_six")

run(p, FEATS7, "pangene797_seven")

run(matched, FEATS6, "matched621_six")

run(matched, FEATS7, "matched621_seven")

per_fold <- bind_rows(all_per_fold)

per_fold$seed <- as.integer(per_fold$seed)

# Write a machine-readable CSV output under the directory declared in config.yaml.
write.csv(per_fold, file.path(OUT, "cv_per_fold_all.csv"), row.names = FALSE)

summ <- bind_rows(all_summary)

write.csv(summ, file.path(OUT, "cv_summary_all.csv"), row.names = FALSE)

yy <- matched$Label

amscore <- matched$am_score

auc_am <- as.numeric(pROC::auc(pROC::roc(yy, amscore, quiet = TRUE)))

pr_am <- PRROC::pr.curve(scores.class0 = amscore[yy == 1], scores.class1 = amscore[yy == 0], curve = FALSE)$auc.integral

pc <- as.integer(amscore >= as.numeric(cfg$comparators$alphamissense_classification_threshold))

sens_am <- sum(pc == 1 & yy == 1)/sum(yy == 1)

spec_am <- sum(pc == 0 & yy == 0)/sum(yy == 0)

amres <- data.frame(cohort = "matched621", model = "AlphaMissense(official)", auc = auc_am, pr_auc = pr_am, 
    sensitivity = sens_am, specificity = spec_am, balanced_acc = (sens_am + spec_am)/2, brier = mean((amscore - 
        yy)^2))

write.csv(amres, file.path(OUT, "alphamissense_matched621.csv"), row.names = FALSE)

cat("AM matched621: AUC", round(auc_am, 4), "Sens", round(sens_am, 4), "Spec", round(spec_am, 4), 
    "\n")

ps <- per_fold %>% group_by(model, seed) %>% summarise(auc = mean(auc), pr_auc = mean(pr_auc), .groups = "drop")

for (cohort in c("brca630", "pangene797", "matched621")) {
    a6 <- ps %>% filter(model == paste0(cohort, "_six"))
    a7 <- ps %>% filter(model == paste0(cohort, "_seven"))
    dd <- merge(a6, a7, by = "seed", suffixes = c("_six", "_seven"))
    d_auc <- dd$auc_seven - dd$auc_six
    cat(sprintf("%s AUC diff (seven-six): mean %.4f sd %.4f range [%.4f, %.4f]\n", cohort, mean(d_auc), 
        sd(d_auc), min(d_auc), max(d_auc)))
    write.csv(data.frame(cohort = cohort, metric = "auc", diff = d_auc), file.path(OUT, paste0("paired_diff_", 
        cohort, ".csv")), row.names = FALSE)
}

