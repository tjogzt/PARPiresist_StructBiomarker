#!/usr/bin/env Rscript
## PARP-ENHANCE-004 C2/C3: 30-seed OOF predictions for the frozen six-feature model on dedup630.
suppressMessages({library(xgboost); library(dplyr)})
setwd("/Users/taozhu/jcode/PARPiresist_StructBiomarker")
OUT <- "results/enhance_004"; dir.create(OUT, showWarnings=FALSE, recursive=TRUE)
FEATS <- c("BLOSUM62","Grantham","Combined_score","Domain_importance","In_functional_domain","Is_PPI_interface")
d <- read.csv("data/processed/dedup_v1/features_brca_dedup_v1.csv")
stopifnot(nrow(d)==630)
SEEDS <- c(49, 1:29)
make_fold <- function(d, seed) {
  set.seed(seed)
  pos <- paste(d$Gene, d$Position, sep=":")
  groups <- unique(pos)
  lab <- sapply(groups, function(p) round(mean(d$Label[pos==p])))
  gf <- rep(NA, length(groups))
  for (l in sort(unique(lab))) {
    gi <- which(lab==l); gi <- gi[sample(length(gi))]
    gf[gi] <- rep(1:5, length.out=length(gi))
  }
  names(gf) <- groups
  gf[pos]
}
params <- list(objective="binary:logistic", eval_metric="auc", max_depth=4, eta=0.05,
               subsample=0.8, colsample_bytree=0.8, nthread=2)
X <- as.matrix(d[,FEATS]); y <- d$Label
all <- list()
for (s in SEEDS) {
  fold <- make_fold(d, s); pred <- rep(NA_real_, nrow(d))
  for (k in 1:5) {
    tr <- which(fold!=k); te <- which(fold==k)
    m <- xgb.train(params, xgb.DMatrix(X[tr,], label=y[tr]), nrounds=100, verbose=0)
    pred[te] <- predict(m, xgb.DMatrix(X[te,]))
  }
  all[[as.character(s)]] <- data.frame(Gene=d$Gene, Position=d$Position, AA_Change=d$AA_Change,
       Label=d$Label, Domain=d$Domain, seed=s, fold=fold, pred_prob=pred)
}
per <- bind_rows(all)
write.csv(per, file.path(OUT,"oof_predictions_per_seed.csv"), row.names=FALSE)
meanpred <- per %>% group_by(Gene, Position, AA_Change, Label, Domain) %>%
  summarise(n_seeds=n(), seed_mean_prob=mean(pred_prob), seed_sd_prob=sd(pred_prob), .groups="drop")
write.csv(meanpred, file.path(OUT,"oof_seed_mean_predictions.csv"), row.names=FALSE)
cat("wrote OOF:", nrow(per), "rows;", nrow(meanpred), "unique variants\n")
