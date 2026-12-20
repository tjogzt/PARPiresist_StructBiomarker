#!/usr/bin/env Rscript
## PARP-ENHANCE-004 C1a: frozen six-feature XGBoost trained on 630 -> predict SGE external variants.
## No tuning; frozen hyperparameters and seed 49 training fit. Thresholds fixed 0.5 / 0.8 / 0.2.
suppressMessages({library(xgboost); library(dplyr)})
setwd("/Users/taozhu/jcode/PARPiresist_StructBiomarker")
OUT <- "results/enhance_004"; dir.create(OUT, showWarnings=FALSE, recursive=TRUE)
FEATS <- c("BLOSUM62","Grantham","Combined_score","Domain_importance","In_functional_domain","Is_PPI_interface")
b <- read.csv("data/processed/dedup_v1/features_brca_dedup_v1.csv")
sge <- read.csv("results/enhance_004/sge_variants_features.csv")
stopifnot(nrow(b)==630, all(FEATS %in% names(b)), all(FEATS %in% names(sge)), !anyNA(sge[,FEATS]))
params <- list(objective="binary:logistic", eval_metric="auc", max_depth=4, eta=0.05,
               subsample=0.8, colsample_bytree=0.8, nthread=2)
set.seed(49)
m <- xgb.train(params, xgb.DMatrix(as.matrix(b[,FEATS]), label=b$Label), nrounds=100, verbose=0)
sge$pred_prob <- predict(m, xgb.DMatrix(as.matrix(sge[,FEATS])))
sge$pred_class_0.5 <- ifelse(sge$pred_prob > 0.5, "likely_pathogenic", "likely_benign")
sge$high_confidence <- ifelse(sge$pred_prob > 0.8 | sge$pred_prob < 0.2, 1L, 0L)
write.csv(sge, file.path(OUT,"sge_predictions.csv"), row.names=FALSE)
cat("wrote sge_predictions.csv n=", nrow(sge), " predicted>0.5=", sum(sge$pred_prob>0.5),
    " high_conf=", sum(sge$high_confidence), "\n")

# C1b: time-independent ClinVar variants after 2026-05-15
cv <- read.csv("results/enhance_004/clinvar_new_variants_features.csv")
stopifnot(nrow(cv)==69, all(FEATS %in% names(cv)), !anyNA(cv[,FEATS]))
cv$pred_prob <- predict(m, xgb.DMatrix(as.matrix(cv[,FEATS])))
cv$pred_class_0.5 <- ifelse(cv$pred_prob > 0.5, "likely_pathogenic", "likely_benign")
cv$high_confidence <- ifelse(cv$pred_prob > 0.8 | cv$pred_prob < 0.2, 1L, 0L)
write.csv(cv, file.path(OUT,"clinvar_new_predictions.csv"), row.names=FALSE)
cat("wrote clinvar_new_predictions.csv n=", nrow(cv), " predicted>0.5=", sum(cv$pred_prob>0.5), "\n")
