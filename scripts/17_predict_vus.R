#!/usr/bin/env Rscript
# Train four dedup-cohort models and predict all 5,238 unique VUS; write clean S12 table.
# Author: Research Team (refactor)
# Created: 2026-12-20
# Inputs: results/intermediate/dedup_v1/{features_brca_dedup_v1,features_pangene_dedup_v1}.csv; results/intermediate/dedup_v1_rerun/vus_unique_input.csv.
# Outputs: results/intermediate/dedup_v1_rerun/vus_predictions_4models_v1_clean.csv; results/tables/table_s12_vus_predictions.csv.
# Usage: Rscript scripts/17_predict_vus.R --config config/config.yaml
suppressMessages({library(xgboost); library(yaml)})
argv_all <- commandArgs(trailingOnly = FALSE); file_arg <- grep("^--file=", argv_all, value = TRUE); root <- if (length(file_arg)) dirname(dirname(normalizePath(sub("^--file=", "", file_arg[1])))) else normalizePath(".")
argv <- commandArgs(trailingOnly = TRUE); ci <- which(argv == "--config"); cfg_path <- if (length(ci) && length(argv) > ci[1]) argv[ci[1] + 1] else file.path(root, "config/config.yaml"); cfg <- yaml::read_yaml(cfg_path); res_path <- function(x) if (grepl("^/", x)) x else file.path(root, x)
INT <- res_path(cfg$paths$intermediate_dir); OUT <- file.path(INT, "dedup_v1_rerun"); TAB <- res_path(cfg$paths$tables_dir); dir.create(TAB, recursive = TRUE, showWarnings = FALSE)
b <- read.csv(file.path(INT, "dedup_v1/features_brca_dedup_v1.csv")); p <- read.csv(file.path(INT, "dedup_v1/features_pangene_dedup_v1.csv")); v <- read.csv(file.path(OUT, "vus_unique_input.csv"))
F6 <- unlist(cfg$model$features$primary); F7 <- unlist(cfg$model$features$sensitivity); stopifnot(nrow(b) == 630, nrow(p) == 797, nrow(v) == 5238)
xgb_params <- list(objective = cfg$model$xgboost$objective, eval_metric = cfg$model$xgboost$eval_metric, max_depth = as.integer(cfg$model$xgboost$max_depth), eta = as.numeric(cfg$model$xgboost$eta), subsample = as.numeric(cfg$model$xgboost$subsample), colsample_bytree = as.numeric(cfg$model$xgboost$colsample_bytree), nthread = as.integer(cfg$model$xgboost$nthread)); nr <- as.integer(cfg$model$xgboost$nrounds); fit_seed <- as.integer(cfg$cv$primary_fit_seed); thr <- as.numeric(cfg$thresholds$prediction)
fitpred <- function(d, cols) { set.seed(fit_seed); m <- xgb.train(xgb_params, xgb.DMatrix(as.matrix(d[, cols]), label = d$Label), nrounds = nr, verbose = 0); predict(m, xgb.DMatrix(as.matrix(v[, cols]))) }
v$Pred_Prob_BRCAonly_six <- fitpred(b, F6); v$Pred_Prob_BRCAonly_seven <- fitpred(b, F7); v$Pred_Prob_Pangene_six <- fitpred(p, F6); v$Pred_Prob_Pangene_seven <- fitpred(p, F7)
for (nm in c("BRCAonly_six", "BRCAonly_seven", "Pangene_six", "Pangene_seven")) { pr <- v[[paste0("Pred_Prob_", nm)]]; v[[paste0("Pred_Class_", nm)]] <- ifelse(pr > thr, "Likely_Pathogenic", "Likely_Benign") }
clean <- v; write.csv(clean, file.path(OUT, "vus_predictions_4models_v1_clean.csv"), row.names = FALSE); write.csv(clean, file.path(TAB, "table_s12_vus_predictions.csv"), row.names = FALSE)
for (nm in c("BRCAonly_six", "BRCAonly_seven", "Pangene_six", "Pangene_seven")) { pr <- v[[paste0("Pred_Prob_", nm)]]; lp <- sum(pr > thr); hc <- sum(pr > as.numeric(cfg$thresholds$high_conf_positive) | pr < as.numeric(cfg$thresholds$high_conf_negative)); cat(sprintf("%-20s likely_pathogenic %d | high_confidence %d\n", nm, lp, hc)) }
cat("wrote clean VUS table:", nrow(clean), "rows x", ncol(clean), "columns\n")
