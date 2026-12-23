#!/usr/bin/env Rscript
# Purpose: FoldX 167-subset bootstrap/DeLong CI and incremental six vs six+FoldX CV.
# Author: Research Team (refactor)
# Created: 2026-12-20
# Inputs: results/intermediate/dedup_v1/foldx_subset_167_v1.csv.
# Outputs: results/intermediate/dedup_v1_rerun/foldx_{subset_*,incremental_*}.csv.
# Usage: Rscript scripts/13_analyze_foldx_subset.R --config config/config.yaml
# Refactor: 2026-12-22 English comments added; dense statements were reflowed by parse/deparse without semantic changes.
# Load only the packages required by this analysis step.
suppressMessages({
    library(pROC)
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

# Derive confidence quantiles from the configured two-sided coverage level.
CI_LO <- (1 - as.numeric(cfg$bootstrap$ci))/2

CI_HI <- 1 - CI_LO

# Convert configured relative paths into absolute paths anchored at the submission root.
res_path <- function(x) if (grepl("^/", x)) x else file.path(root, x)

out_dir <- file.path(res_path(cfg$paths$intermediate_dir), "dedup_v1_rerun")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

seed0 <- as.integer(cfg$bootstrap$seed)

# Set the configured random seed before the stochastic operation for reproducibility.
set.seed(seed0)

B <- as.integer(cfg$bootstrap$foldx_n)

THR <- as.numeric(cfg$thresholds$prediction)

# Record configured expected counts as named scalars so validation and export share one source.
EXP_N <- as.integer(cfg$cohorts$expected_foldx_subset_n)

EXP_POS <- as.integer(cfg$cohorts$expected_foldx_subset_pathogenic_n)

EXP_NEG <- as.integer(cfg$cohorts$expected_foldx_subset_benign_n)


fx <- read.csv(file.path(res_path(cfg$paths$intermediate_dir), "dedup_v1/foldx_subset_167_v1.csv"))

# Fail fast when input row counts or key columns do not match the expected canonical schema.
stopifnot(nrow(fx) == EXP_N, sum(fx$Label) == EXP_POS, sum(fx$Label == 0) == EXP_NEG, all(fx$status == "ok"), 
    all(is.finite(fx$foldx_ddg)))

r <- roc(fx$Label, fx$foldx_ddg, quiet = TRUE)

auc_obs <- as.numeric(auc(r))

dl <- as.numeric(ci.auc(r, method = "delong"))

bp <- vector("numeric", B)

pos <- which(fx$Label == 1)

neg <- which(fx$Label == 0)

for (b in 1:B) {
    ii <- c(sample(pos, length(pos), replace = TRUE), sample(neg, length(neg), replace = TRUE))
    bp[b] <- as.numeric(auc(roc(fx$Label[ii], fx$foldx_ddg[ii], quiet = TRUE)))
}

ci_boot <- quantile(bp, c(CI_LO, CI_HI), names = FALSE)

cat(sprintf("FoldX AUC %.4f; DeLong 95%% CI %.4f-%.4f; stratified bootstrap 95%% CI %.4f-%.4f\n", 
    auc_obs, dl[1], dl[3], ci_boot[1], ci_boot[2]))

cmp <- list(BLOSUM62 = -fx$BLOSUM62, Grantham = fx$Grantham, Combined = fx$Combined_score, Domain_importance = fx$Domain_importance, 
    In_functional_domain = fx$In_functional_domain, Is_PPI_interface = fx$Is_PPI_interface)

rows <- list()

for (nm in names(cmp)) {
    rr <- roc(fx$Label, cmp[[nm]], quiet = TRUE)
    rows[[nm]] <- data.frame(comparator = nm, auc = as.numeric(auc(rr)))
}

rows[["FoldX_ddG"]] <- data.frame(comparator = "FoldX_ddG", auc = auc_obs)

auc_df <- do.call(rbind, rows)

auc_df$auc_foldx_minus_comparator <- auc_obs - auc_df$auc

# Write a machine-readable CSV output under the directory declared in config.yaml.
write.csv(auc_df, file.path(out_dir, "foldx_subset_auc.csv"), row.names = FALSE)

cmp2 <- list(BLOSUM62 = -fx$BLOSUM62, Grantham = fx$Grantham)

bd <- list()

for (nm in names(cmp2)) {
    set.seed(seed0)
    d <- vector("numeric", B)
    for (b in 1:B) {
        ii <- c(sample(pos, length(pos), replace = TRUE), sample(neg, length(neg), replace = TRUE))
        d[b] <- as.numeric(auc(roc(fx$Label[ii], fx$foldx_ddg[ii], quiet = TRUE))) - as.numeric(auc(roc(fx$Label[ii], 
            cmp2[[nm]][ii], quiet = TRUE)))
    }
    bd[[nm]] <- data.frame(comparator = nm, diff_auc = auc_obs - as.numeric(auc(roc(fx$Label, cmp2[[nm]], 
        quiet = TRUE))), boot_lo = quantile(d, CI_LO, names = FALSE), boot_hi = quantile(d, CI_HI, 
        names = FALSE), boot_sd = sd(d), p_boot_gt0 = mean(d > 0))
}

write.csv(do.call(rbind, bd), file.path(out_dir, "foldx_subset_auc_diff_bootstrap.csv"), row.names = FALSE)

SEEDS <- as.integer(unlist(cfg$cv$seeds))

F6 <- unlist(cfg$model$features$primary)

NF <- as.integer(cfg$cv$n_folds)

nr <- as.integer(cfg$model$xgboost$nrounds)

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
    X <- as.matrix(d[, cols])
    y <- d$Label
    pred <- rep(NA_real_, nrow(d))
    out <- list()
    for (k in 1:NF) {
        tr <- which(fold != k)
        te <- which(fold == k)
        m <- xgb.train(xgb_params, xgb.DMatrix(X[tr, ], label = y[tr]), nrounds = nr, verbose = 0)
        pr <- predict(m, xgb.DMatrix(X[te, ]))
        pred[te] <- pr
        yy <- y[te]
        out[[k]] <- data.frame(fold = k, auc = as.numeric(auc(roc(yy, pr, quiet = TRUE))), sensitivity = sum(pr > THR & yy == 1)/sum(yy == 1), specificity = sum(pr <= THR & yy == 0)/sum(yy == 0))
    }
    rr <- do.call(rbind, out)
    rr$seed <- seed
    rr$pooled_auc <- as.numeric(auc(roc(y, pred)))
    rr
}

fx$foldx_ddg <- as.numeric(fx$foldx_ddg)

res <- list()

for (nm in c("six", "six_plus_FoldX")) {
    cols <- if (nm == "six") 
        F6
    else c(F6, "foldx_ddg")
    r0 <- lapply(SEEDS, function(s) {
        x <- cv_once(fx, cols, s)
        x$model <- nm
        x
    })
    res[[nm]] <- do.call(rbind, r0)
}

inc <- do.call(rbind, res)

write.csv(inc, file.path(out_dir, "foldx_incremental_cv_per_fold.csv"), row.names = FALSE)

seedm <- inc %>% group_by(model, seed) %>% summarise(auc = mean(auc), sensitivity = mean(sensitivity), 
    specificity = mean(specificity), .groups = "drop")

write.csv(seedm, file.path(out_dir, "foldx_incremental_cv_seed_means.csv"), row.names = FALSE)

summ <- seedm %>% group_by(model) %>% summarise(n_seeds = n(), auc_mean = mean(auc), auc_sd = sd(auc), 
    auc_lo = quantile(auc, CI_LO), auc_hi = quantile(auc, CI_HI), sensitivity_mean = mean(sensitivity), 
    specificity_mean = mean(specificity), .groups = "drop")

# Draw the assembled figure.
print(summ)

w <- reshape(as.data.frame(seedm[, c("model", "seed", "auc")]), idvar = "seed", timevar = "model", 
    direction = "wide")

names(w) <- c("seed", "auc_six", "auc_six_plus_FoldX")

w$diff <- w$auc_six_plus_FoldX - w$auc_six

write.csv(w, file.path(out_dir, "foldx_incremental_paired.csv"), row.names = FALSE)

write.csv(data.frame(comparison = "six_plus_FoldX_minus_six", n_seeds = nrow(w), mean_diff = mean(w$diff), 
    sd_diff = sd(w$diff), min_diff = min(w$diff), max_diff = max(w$diff), n_positive = sum(w$diff > 
        0)), file.path(out_dir, "foldx_incremental_summary.csv"), row.names = FALSE)

write.csv(data.frame(cohort = "foldx_subset_167", n = EXP_N, pathogenic = EXP_POS, benign = EXP_NEG, auc_obs = auc_obs, 
    delong_lo = dl[1], delong_hi = dl[3], bootstrap_lo = ci_boot[1], bootstrap_hi = ci_boot[2]), 
    # Construct output and input locations with platform-independent path joins.
    file.path(out_dir, "foldx_subset_ci.csv"), row.names = FALSE)

cat("FoldX bootstrap + incremental CV complete\n")

