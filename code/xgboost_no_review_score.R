## Main 644 model WITHOUT Review_score (position-grouped 5-fold CV, fixed 100 rounds)
suppressMessages({library(xgboost); library(pROC); library(caret); library(dplyr)})
setwd(Sys.getenv("PROJECT_ROOT", "."))
features <- read.csv("data/processed/features_scored.csv", stringsAsFactors=FALSE)
feature_cols_full <- c("BLOSUM62","Grantham","Combined_score","Domain_importance","In_functional_domain","Is_PPI_interface","Review_score")

run_cv <- function(feature_cols, seed=49, nrounds=100, tag="full") {
  set.seed(seed)
  df <- features[complete.cases(features[, c(feature_cols,"Label")]), ]
  X <- as.matrix(df[, feature_cols]); y <- df$Label
  pos <- paste(df$Gene, df$Position, sep=":")
  groups <- unique(pos)
  lab <- sapply(groups, function(p) round(mean(y[pos==p])))
  gf <- rep(NA, length(groups))
  for (l in sort(unique(lab))) { gi <- which(lab==l); gi <- gi[sample(length(gi))]; gf[gi] <- rep(1:5, length.out=length(gi)) }
  names(gf) <- groups; fold_of <- gf[pos]
  params <- list(objective="binary:logistic", eval_metric="auc", max_depth=4, eta=0.05,
                 subsample=0.8, colsample_bytree=0.8, nthread=2)
  res <- lapply(1:5, function(k) {
    tr <- which(fold_of!=k); te <- which(fold_of==k)
    m <- xgb.train(params, xgb.DMatrix(X[tr,], label=y[tr]), nrounds=nrounds, verbose=0)
    pr <- predict(m, xgb.DMatrix(X[te,]))
    a <- as.numeric(auc(roc(y[te], pr, quiet=TRUE)))
    cm <- confusionMatrix(factor(ifelse(pr>0.5,1,0), levels=c(0,1)), factor(y[te], levels=c(0,1)))
    data.frame(fold=k, auc=a, sensitivity=cm$byClass["Sensitivity"], specificity=cm$byClass["Specificity"], accuracy=cm$overall["Accuracy"])
  })
  r <- bind_rows(res)
  cat(sprintf("[%s] n=%d | AUC %.4f ± %.4f | Sens %.4f | Spec %.4f\n", tag, nrow(df),
      mean(r$auc), sd(r$auc), mean(r$sensitivity), mean(r$specificity)))
  r
}
r_full <- run_cv(feature_cols_full, tag="full7")
r_no <- run_cv(setdiff(feature_cols_full, "Review_score"), tag="noReview6")
write.csv(r_full, "results/cv_results_xgboost_644_full_repro.csv", row.names=FALSE)
write.csv(r_no, "results/cv_results_xgboost_644_no_review.csv", row.names=FALSE)
