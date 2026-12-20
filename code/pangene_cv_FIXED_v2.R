## P0b: unified seed-49 position-grouped 5-fold CV for all pan-gene analyses.
## Corrected 986-variant feature table: BRCA rows use the same features as the 644 main model
## (Review_score and Is_PPI_interface were previously zeroed/constant in the older pan-gene table).
## Input: data/processed/features_pangene_v2.csv (986 rows; 644 BRCA1/2 + 342 non-BRCA variants).
suppressMessages({library(xgboost); library(caret); library(pROC)})
setwd(getwd())  # run from project root

feature_cols <- c('BLOSUM62','Grantham','Combined_score','Domain_importance',
                  'In_functional_domain','Is_PPI_interface','Review_score')
params <- list(objective='binary:logistic', eval_metric='auc', max_depth=4, eta=0.05,
               subsample=0.8, colsample_bytree=0.8, nthread=2)
NROUNDS <- 100
SEED <- 49

features <- read.csv('data/processed/features_pangene_v2.csv', stringsAsFactors=FALSE)
features$Label <- as.numeric(features$Label)
stopifnot(nrow(features) == 986, all(complete.cases(features[, c(feature_cols,'Label')])))

run_xgb_cv <- function(df, group_name, fc=feature_cols, seed=SEED, k=5) {
  set.seed(seed)
  pos_key <- paste(df$Gene, df$Position, sep=':')
  pos_groups <- unique(pos_key)
  pos_labels <- sapply(pos_groups, function(p) {
    idx <- which(pos_key == p); round(mean(as.numeric(df$Label[idx])))
  })
  grp_fold <- rep(NA_integer_, length(pos_groups))
  for (lab in sort(unique(pos_labels))) {
    gi <- which(pos_labels == lab)
    gi <- gi[sample(length(gi))]
    grp_fold[gi] <- rep(1:k, length.out=length(gi))
  }
  names(grp_fold) <- pos_groups
  fold_of_variant <- grp_fold[pos_key]
  res <- list()
  for (fold_i in 1:k) {
    test_idx <- which(fold_of_variant == fold_i)
    train_idx <- which(fold_of_variant != fold_i)
    X_train <- as.matrix(sapply(df[train_idx, fc, drop=FALSE], as.numeric))
    y_train <- as.numeric(df$Label[train_idx])
    X_test <- as.matrix(sapply(df[test_idx, fc, drop=FALSE], as.numeric))
    y_test <- as.numeric(df$Label[test_idx])
    dtr <- xgb.DMatrix(X_train, label=y_train)
    dtest <- xgb.DMatrix(X_test, label=y_test)
    model <- xgb.train(params, dtr, nrounds=NROUNDS, verbose=0)
    pred_prob <- predict(model, dtest)
    roc_obj <- roc(y_test, pred_prob, quiet=TRUE)
    pred_class <- ifelse(pred_prob > 0.5, 1, 0)
    cm <- confusionMatrix(factor(pred_class, levels=c(0,1)), factor(y_test, levels=c(0,1)))
    res[[fold_i]] <- data.frame(analysis=group_name, fold=fold_i, auc=as.numeric(auc(roc_obj)),
        sensitivity=as.numeric(cm$byClass['Sensitivity']),
        specificity=as.numeric(cm$byClass['Specificity']),
        accuracy=as.numeric(cm$overall['Accuracy']), n_test=length(y_test),
        n_train=length(train_idx), stringsAsFactors=FALSE)
  }
  list(folds=do.call(rbind, res), fold_of_variant=fold_of_variant, df=df)
}

df_brca <- features[features$Gene %in% c('BRCA1','BRCA2'), ]
df_atm <- features[features$Gene == 'ATM', ]
df_non <- features[!features$Gene %in% c('BRCA1','BRCA2'), ]
df_all <- features
stopifnot(nrow(df_brca)==644, nrow(df_atm)==202, nrow(df_non)==342, nrow(df_all)==986)

groups <- list('BRCA1/2 only'=df_brca, 'ATM only'=df_atm,
               'Pooled non-BRCA (8 genes)'=df_non, 'All 10 genes combined'=df_all)
cv <- lapply(names(groups), function(nm) run_xgb_cv(groups[[nm]], nm, seed=SEED))
names(cv) <- names(groups)
folds <- do.call(rbind, lapply(cv, function(x) x$folds))
write.csv(folds, 'results/pan_gene_cv_folds_FIXED.csv', row.names=FALSE)

summ <- do.call(rbind, lapply(names(cv), function(nm) {
  f <- cv[[nm]]$folds
  data.frame(Experiment=nm, N=nrow(groups[[nm]]), AUC=mean(f$auc), AUC_SD=sd(f$auc),
             Sensitivity=mean(f$sensitivity), Specificity=mean(f$specificity), stringsAsFactors=FALSE)
}))
write.csv(summ, 'results/pan_gene_results.csv', row.names=FALSE)

fmt <- data.frame(Model=sub('BRCA1/2 only','BRCA1/2 only',summ$Experiment), N=summ$N,
                  AUC=sprintf('%.3f±%.3f', summ$AUC, summ$AUC_SD),
                  Sens=sprintf('%.3f', summ$Sensitivity),
                  Spec=sprintf('%.3f', summ$Specificity), stringsAsFactors=FALSE)
write.csv(fmt, 'results/pan_gene_final_summary.csv', row.names=FALSE)
print(summ, row.names=FALSE)

## Check exact agreement of the BRCA-only group with the already published 644 main folds
mainf <- read.csv('results/cv_results_xgboost_644_FIXED.csv')
bf <- cv[['BRCA1/2 only']]$folds
cat('BRCA-only mean AUC:', mean(bf$auc), 'SD:', sd(bf$auc), '\n')
cat('BRCA-only per-fold equals main:', isTRUE(all.equal(bf$auc, mainf$auc)), '\n')

## Save fold assignment for audit (all 986 rows, long format)
fam <- do.call(rbind, lapply(names(cv), function(nm) {
  d <- groups[[nm]]
  data.frame(analysis=nm, Gene=d$Gene, Position=d$Position, AA_Change=d$AA_Change,
             fold=as.integer(cv[[nm]]$fold_of_variant), stringsAsFactors=FALSE)
}))
write.csv(fam, 'results/pan_gene_fold_assignments_FIXED.csv', row.names=FALSE)
cat('wrote folds, results, summary, assignments\n')
