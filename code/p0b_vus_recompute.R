## P0b: recompute unique-VUS predictions and model sensitivity comparisons after seed-49 pan-gene rerun.
suppressMessages({library(xgboost); library(caret); library(pROC)})
feature_cols <- c('BLOSUM62','Grantham','Combined_score','Domain_importance',
                  'In_functional_domain','Is_PPI_interface','Review_score')
params <- list(objective='binary:logistic', eval_metric='auc', max_depth=4, eta=0.05,
               subsample=0.8, colsample_bytree=0.8, nthread=2)
NROUNDS <- 100; SEED <- 49
features <- read.csv('data/processed/features_pangene_v2.csv', stringsAsFactors=FALSE)
features$Label <- as.numeric(features$Label)
stopifnot(nrow(features) == 986, all(complete.cases(features[, c(feature_cols,'Label')])))

train_model <- function(df, fc) {
  set.seed(SEED)
  xgb.train(params, xgb.DMatrix(as.matrix(sapply(df[, fc, drop=FALSE], as.numeric)), label=df$Label),
            nrounds=NROUNDS, verbose=0)
}
pred_prob <- function(model, df, fc) {
  predict(model, xgb.DMatrix(as.matrix(sapply(df[, fc, drop=FALSE], as.numeric))))
}

## Full all-986 pan-gene model (seed 49) and its feature importance
model_all <- train_model(features, feature_cols)
imp <- xgb.importance(feature_names=feature_cols, model=model_all)
write.csv(imp, 'results/pan_gene_feature_importance_FIXED.csv', row.names=FALSE)
cat('New pan-gene feature importance:\n'); print(imp, row.names=FALSE)

## BRCA-only 644 model (same features; for VUS prediction consistency only)
brca <- features[features$Gene %in% c('BRCA1','BRCA2'), ]
model_brca <- train_model(brca, feature_cols)

## No-Review_score sensitivity model: same seed and same fold scheme for CV; refit full model
nr_cols <- setdiff(feature_cols, 'Review_score')
set.seed(SEED)
pos_key <- paste(features$Gene, features$Position, sep=':')
pos_groups <- unique(pos_key)
pos_labels <- sapply(pos_groups, function(p) round(mean(features$Label[pos_key == p])))
grp_fold <- rep(NA_integer_, length(pos_groups))
for (lab in sort(unique(pos_labels))) { gi <- which(pos_labels == lab); gi <- gi[sample(length(gi))]; grp_fold[gi] <- rep(1:5, length.out=length(gi)) }
names(grp_fold) <- pos_groups
fold_of_variant <- grp_fold[pos_key]
fold_rows <- list()
# Same protocol as the primary CV: set.seed(49) once before fold assignment; no per-fold re-seed.
for (fold_i in 1:5) {
  te <- which(fold_of_variant == fold_i); tr <- which(fold_of_variant != fold_i)
  m <- xgb.train(params, xgb.DMatrix(as.matrix(features[tr, nr_cols, drop=FALSE]), label=features$Label[tr]), nrounds=NROUNDS, verbose=0)
  p <- predict(m, xgb.DMatrix(as.matrix(features[te, nr_cols, drop=FALSE])))
  r <- roc(features$Label[te], p, quiet=TRUE)
  pc <- ifelse(p > .5, 1, 0); cm <- confusionMatrix(factor(pc, levels=c(0,1)), factor(features$Label[te], levels=c(0,1)))
  fold_rows[[fold_i]] <- data.frame(fold=fold_i, auc=as.numeric(auc(r)), sensitivity=as.numeric(cm$byClass['Sensitivity']),
      specificity=as.numeric(cm$byClass['Specificity']), accuracy=as.numeric(cm$overall['Accuracy']), n_test=length(te))
}
nr_folds <- do.call(rbind, fold_rows); write.csv(nr_folds, 'results/pan_gene_no_review_cv_folds.csv', row.names=FALSE)
cat('No-Review_score all-986 CV:\n'); print(nr_folds); cat('AUC mean/sd', mean(nr_folds$auc), sd(nr_folds$auc), '\n')
model_nr <- train_model(features, nr_cols)

## VUS predictions: primary = unique protein variants (5,238); raw records retained as audit
vus_unique <- read.csv('results/vus_predictions_dedup.csv', stringsAsFactors=FALSE)
vus_records <- read.csv('results/vus_predictions_final.csv', stringsAsFactors=FALSE)
stopifnot(nrow(vus_unique) == 5238, nrow(vus_records) == 10708,
          !anyDuplicated(vus_unique[c('Gene','AA_Change')]),
          all(complete.cases(vus_unique[, feature_cols])),
          all(complete.cases(vus_records[, feature_cols])))
vus_unique$Pred_Prob <- pred_prob(model_all, vus_unique, feature_cols)
vus_unique$Pred_Class <- ifelse(vus_unique$Pred_Prob > .5, 'Likely_Pathogenic', 'Likely_Benign')
vus_unique$Pred_Prob_BRCA_only <- pred_prob(model_brca, vus_unique, feature_cols)
vus_unique$Pred_Class_BRCA_only <- ifelse(vus_unique$Pred_Prob_BRCA_only > .5, 'Likely_Pathogenic', 'Likely_Benign')
vus_unique$Pred_Prob_no_Review_score <- pred_prob(model_nr, vus_unique, nr_cols)
vus_unique$Pred_Class_no_Review_score <- ifelse(vus_unique$Pred_Prob_no_Review_score > .5, 'Likely_Pathogenic', 'Likely_Benign')
vus_records$Pred_Prob <- pred_prob(model_all, vus_records, feature_cols)
vus_records$Pred_Class <- ifelse(vus_records$Pred_Prob > .5, 'Likely_Pathogenic', 'Likely_Benign')
write.csv(vus_unique, 'results/vus_predictions_dedup_v2.csv', row.names=FALSE)
write.csv(vus_records, 'results/vus_predictions_records_v2.csv', row.names=FALSE)

agree <- function(p1, p2) {
  c <- mean((p1 > .5) == (p2 > .5))
  h1 <- (p1 > .8) | (p1 < .2); h2 <- (p2 > .8) | (p2 < .2)
  data.frame(spearman=cor(p1,p2,method='spearman'), pearson=cor(p1,p2), mean_abs_diff=mean(abs(p1-p2)),
             class_agreement=c, class_discordant=sum((p1 > .5) != (p2 > .5)),
             highconf_agreement=mean(h1 == h2), both_highconf=sum(h1 & h2), highconf_full=sum(h1), highconf_other=sum(h2))
}
ac1 <- agree(vus_unique$Pred_Prob, vus_unique$Pred_Prob_BRCA_only)
ac2 <- agree(vus_unique$Pred_Prob, vus_unique$Pred_Prob_no_Review_score)
cons <- rbind(data.frame(comparison='pan_gene_all986_vs_BRCA_only', n=5238, ac1),
              data.frame(comparison='pan_gene_all986_vs_no_Review_score', n=5238, ac2))
write.csv(cons, 'results/vus_prediction_consistency_v2.csv', row.names=FALSE)
cat('\nVUS predictions new:\n')
cat('total unique', nrow(vus_unique), 'likely pathogenic', sum(vus_unique$Pred_Prob > .5), 'likely benign', sum(vus_unique$Pred_Prob <= .5), 'high confidence', sum((vus_unique$Pred_Prob > .8) | (vus_unique$Pred_Prob < .2)), '\n')
cat('per gene/class:\n'); print(table(vus_unique$Gene, vus_unique$Pred_Class))
cat('\nVUS consistency:\n'); print(cons, row.names=FALSE)
cat('\nNo-review VUS likely pathogenic/highconf:', sum(vus_unique$Pred_Prob_no_Review_score > .5), sum((vus_unique$Pred_Prob_no_Review_score > .8) | (vus_unique$Pred_Prob_no_Review_score < .2)), '\n')
cat('BRCA-only VUS likely pathogenic/highconf:', sum(vus_unique$Pred_Prob_BRCA_only > .5), sum((vus_unique$Pred_Prob_BRCA_only > .8) | (vus_unique$Pred_Prob_BRCA_only < .2)), '\n')
cat('\nTop 10 pathogenic new model:\n'); print(head(vus_unique[order(-vus_unique$Pred_Prob), c('Gene','AA_Change','Pred_Prob','BLOSUM62','Grantham','Domain')], 10), row.names=FALSE)
cat('\nTop 10 benign new model:\n'); print(head(vus_unique[order(vus_unique$Pred_Prob), c('Gene','AA_Change','Pred_Prob','BLOSUM62','Grantham','Domain')], 10), row.names=FALSE)
cat('\nAll-986 new feature importance percentages:\n'); print(data.frame(feature=imp$Feature, gain_pct=imp$Gain*100), row.names=FALSE)
