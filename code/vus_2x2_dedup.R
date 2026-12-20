## VUS 2x2: train on dedup 630 (BRCA-only) and 797 (pan-gene), 6-feature and 7-feature; predict 5238 unique VUS
suppressMessages({library(xgboost); library(dplyr)})
setwd(Sys.getenv("PROJECT_ROOT", "."))
OUT <- "results/dedup_v1_rerun"
F6 <- c("BLOSUM62","Grantham","Combined_score","Domain_importance","In_functional_domain","Is_PPI_interface")
F7 <- c(F6,"Review_score")
b <- read.csv("data/processed/dedup_v1/features_brca_dedup_v1.csv")
p <- read.csv("data/processed/dedup_v1/features_pangene_dedup_v1.csv")
v <- read.csv("results/vus_predictions_dedup_v2.csv")
cat("VUS n", nrow(v), " NA in F7:", sum(!complete.cases(v[,F7])), "\n")
params <- list(objective="binary:logistic", eval_metric="auc", max_depth=4, eta=0.05, subsample=0.8, colsample_bytree=0.8, nthread=2)
fitpred <- function(d, cols) {
  set.seed(49)
  m <- xgb.train(params, xgb.DMatrix(as.matrix(d[,cols]), label=d$Label), nrounds=100, verbose=0)
  predict(m, xgb.DMatrix(as.matrix(v[,cols])))
}
v$Pred_Prob_BRCAonly_six <- fitpred(b, F6)
v$Pred_Prob_BRCAonly_seven <- fitpred(b, F7)
v$Pred_Prob_Pangene_six <- fitpred(p, F6)
v$Pred_Prob_Pangene_seven <- fitpred(p, F7)
for (nm in c("BRCAonly_six","BRCAonly_seven","Pangene_six","Pangene_seven")) {
  pr <- v[[paste0("Pred_Prob_",nm)]]
  v[[paste0("Pred_Class_",nm)]] <- ifelse(pr > 0.5, "Likely_Pathogenic","Likely_Benign")
}
write.csv(v, file.path(OUT, "vus_predictions_4models_v1.csv"), row.names=FALSE)
for (nm in c("BRCAonly_six","BRCAonly_seven","Pangene_six","Pangene_seven")) {
  pr <- v[[paste0("Pred_Prob_",nm)]]
  lp <- sum(pr>0.5); hc <- sum(pr>0.8 | pr<0.2)
  cat(sprintf("%-20s likely_pathogenic %d (%.1f%%) | high_confidence %d (%.1f%%)\n", nm, lp, 100*lp/length(pr), hc, 100*hc/length(pr)))
}
