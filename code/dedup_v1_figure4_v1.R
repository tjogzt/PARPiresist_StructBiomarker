#!/usr/bin/env Rscript
## Dedup v1 Figure 4: six-feature 630 main model ROC, seed AUC distribution, feature importance.
suppressMessages({library(xgboost); library(pROC); library(ggplot2); library(dplyr)})
b <- read.csv("data/processed/dedup_v1/features_brca_dedup_v1.csv")
F6 <- c("BLOSUM62","Grantham","Combined_score","Domain_importance","In_functional_domain","Is_PPI_interface")
stopifnot(nrow(b)==630, all(complete.cases(b[,F6])), !anyDuplicated(paste(b$Gene,b$Position,b$AA_Change)))
make_fold <- function(d, seed) {
  set.seed(seed); pos <- paste(d$Gene,d$Position,sep=":"); groups <- unique(pos)
  lab <- sapply(groups,function(p) round(mean(d$Label[pos==p]))); gf <- rep(NA_integer_,length(groups))
  for (l in sort(unique(lab))) { gi <- which(lab==l); gi <- gi[sample(length(gi))]; gf[gi] <- rep(1:5,length.out=length(gi)) }
  names(gf) <- groups; gf[pos]
}
set.seed(49); fold <- make_fold(b,49); X <- as.matrix(b[,F6]); y <- b$Label
params <- list(objective="binary:logistic",eval_metric="auc",max_depth=4,eta=.05,subsample=.8,colsample_bytree=.8,nthread=2)
pred <- rep(NA_real_, nrow(b)); fold_auc <- numeric(5)
for (k in 1:5) { tr <- which(fold!=k); te <- which(fold==k)
  m <- xgb.train(params, xgb.DMatrix(X[tr,],label=y[tr]), nrounds=100, verbose=0)
  pred[te] <- predict(m,xgb.DMatrix(X[te,])); fold_auc[k] <- as.numeric(auc(roc(y[te],pred[te],quiet=TRUE)))
}
out <- data.frame(Gene=b$Gene, Position=b$Position, AA_Change=b$AA_Change, Label=y, oof_prob=pred, fold=fold)
write.csv(out,"results/dedup_v1_rerun/brca630_six_oof_seed49.csv", row.names=FALSE)
cat("seed49 fold AUCs:", round(fold_auc,4), " pooled OOF AUC:", round(as.numeric(auc(roc(y,pred,quiet=TRUE))),4), "\n")
cat("pooled OOF PR-AUC:", round(as.numeric(PRROC::pr.curve(scores.class0=pred[y==1],scores.class1=pred[y==0],curve=FALSE)$auc.integral),4),"\n")
set.seed(49); full <- xgb.train(params, xgb.DMatrix(X,label=y), nrounds=100, verbose=0)
imp <- xgb.importance(feature_names=F6, model=full); imp$Gain_pct <- imp$Gain*100
write.csv(imp,"results/dedup_v1_rerun/brca630_six_feature_importance.csv",row.names=FALSE)
print(imp[,c("Feature","Gain","Gain_pct")])
# seed-level AUC distribution from saved per-fold results
pf <- read.csv("results/dedup_v1_rerun/cv_per_fold_all.csv") %>% filter(model=="brca630_six")
seed_auc <- pf %>% group_by(seed) %>% summarise(auc=mean(auc),.groups="drop")
write.csv(seed_auc,"results/dedup_v1_rerun/brca630_six_seed_auc.csv",row.names=FALSE)
cat("seed mean AUC range:",range(seed_auc$auc)," mean:",mean(seed_auc$auc)," sd:",sd(seed_auc$auc),"\n")
