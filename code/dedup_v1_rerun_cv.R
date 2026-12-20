#!/usr/bin/env Rscript
## Step 2 rerun on dedup v1 (unique protein variants): 630 BRCA, 797 pan-gene, 621 matched AM.
## Six-feature (no Review_score) primary; seven-feature sensitivity. Repeated position-grouped CV.
suppressMessages({library(xgboost); library(pROC); library(PRROC); library(caret); library(dplyr)})
setwd(Sys.getenv("PROJECT_ROOT", "."))
OUT <- "results/dedup_v1_rerun"; dir.create(OUT, showWarnings=FALSE, recursive=TRUE)

FEATS6 <- c("BLOSUM62","Grantham","Combined_score","Domain_importance","In_functional_domain","Is_PPI_interface")
FEATS7 <- c(FEATS6, "Review_score")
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

cv_once <- function(d, cols, seed, nrounds=100) {
  fold <- make_fold(d, seed)
  params <- list(objective="binary:logistic", eval_metric="auc", max_depth=4, eta=0.05,
                 subsample=0.8, colsample_bytree=0.8, nthread=2)
  X <- as.matrix(d[, cols]); y <- d$Label
  res <- list(); preds <- rep(NA_real_, nrow(d))
  for (k in 1:5) {
    tr <- which(fold != k); te <- which(fold == k)
    m <- xgb.train(params, xgb.DMatrix(X[tr,], label=y[tr]), nrounds=nrounds, verbose=0)
    pr <- predict(m, xgb.DMatrix(X[te,]))
    preds[te] <- pr; yy <- y[te]
    auc <- as.numeric(pROC::auc(pROC::roc(yy, pr, quiet=TRUE)))
    pr_auc <- PRROC::pr.curve(scores.class0=pr[yy==1], scores.class1=pr[yy==0], curve=FALSE)$auc.integral
    pc <- as.integer(pr > 0.5)
    sens <- sum(pc==1 & yy==1)/sum(yy==1); spec <- sum(pc==0 & yy==0)/sum(yy==0)
    res[[k]] <- data.frame(fold=k, auc=auc, pr_auc=pr_auc, sensitivity=sens, specificity=spec,
                           balanced_acc=(sens+spec)/2, brier=mean((pr-yy)^2), accuracy=mean(pc==yy))
  }
  r <- bind_rows(res)
  r$seed <- seed
  r$pooled_auc <- as.numeric(pROC::auc(pROC::roc(y, preds, quiet=TRUE)))
  r$pooled_pr_auc <- PRROC::pr.curve(scores.class0=preds[y==1], scores.class1=preds[y==0], curve=FALSE)$auc.integral
  attr(r,"preds") <- preds
  r
}

summarize_seeds <- function(d, cols, seeds, tag) {
  per <- list()
  for (s in seeds) {
    r <- cv_once(d, cols, s)
    r$model <- tag
    per[[as.character(s)]] <- r
  }
  per <- bind_rows(per)
  per_seed <- per %>% group_by(model, seed) %>% summarise(auc=mean(auc), pr_auc=mean(pr_auc),
    sensitivity=mean(sensitivity), specificity=mean(specificity), balanced_acc=mean(balanced_acc),
    brier=mean(brier), accuracy=mean(accuracy), pooled_auc=first(pooled_auc), .groups="drop")
  sm <- per_seed %>% summarise(across(c(auc,pr_auc,sensitivity,specificity,balanced_acc,brier,accuracy,pooled_auc),
     list(mean=mean, sd=sd, lo=~quantile(.,0.025), hi=~quantile(.,0.975))))
  list(per_fold=per, per_seed=per_seed, summary=sm)
}

## ---------- cohorts ----------
b <- read.csv("data/processed/dedup_v1/features_brca_dedup_v1.csv")   # 630
p <- read.csv("data/processed/dedup_v1/features_pangene_dedup_v1.csv") # 797
am <- read.csv("data/processed/features_with_am.csv")[, c("Gene","AA_Change","am_score")]
am <- am[!duplicated(paste(am$Gene, am$AA_Change)), ]
m <- merge(b, am, by=c("Gene","AA_Change"), all.x=TRUE)
matched <- m[!is.na(m$am_score), ]
cat("630:", nrow(b), " 797:", nrow(p), " matched AM:", nrow(matched), "\n")

all_per_fold <- list(); all_summary <- list()
run <- function(d, cols, tag, seeds=SEEDS) {
  cat("running", tag, "n=", nrow(d), "...\n"); flush.console()
  x <- summarize_seeds(d, cols, seeds, tag)
  x$per_fold$model <- tag
  all_per_fold[[tag]] <<- x$per_fold
  all_summary[[tag]] <<- x$summary %>% mutate(model=tag, .before=1)
  cat(sprintf("  %s: AUC %.4f (mean over seeds)\n", tag, x$summary$auc_mean)); flush.console()
  x
}
run(b, FEATS6, "brca630_six")
run(b, FEATS7, "brca630_seven")
run(p, FEATS6, "pangene797_six")
run(p, FEATS7, "pangene797_seven")
run(matched, FEATS6, "matched621_six")
run(matched, FEATS7, "matched621_seven")

per_fold <- bind_rows(all_per_fold); per_fold$seed <- as.integer(per_fold$seed)
write.csv(per_fold, file.path(OUT, "cv_per_fold_all.csv"), row.names=FALSE)
summ <- bind_rows(all_summary)
write.csv(summ, file.path(OUT, "cv_summary_all.csv"), row.names=FALSE)

## AlphaMissense comparison on matched-621
yy <- matched$Label; amscore <- matched$am_score
auc_am <- as.numeric(pROC::auc(pROC::roc(yy, amscore, quiet=TRUE)))
pr_am <- PRROC::pr.curve(scores.class0=amscore[yy==1], scores.class1=amscore[yy==0], curve=FALSE)$auc.integral
pc <- as.integer(amscore >= 0.564)
sens_am <- sum(pc==1 & yy==1)/sum(yy==1); spec_am <- sum(pc==0 & yy==0)/sum(yy==0)
amres <- data.frame(cohort="matched621", model="AlphaMissense(official)", auc=auc_am, pr_auc=pr_am,
  sensitivity=sens_am, specificity=spec_am, balanced_acc=(sens_am+spec_am)/2, brier=mean((amscore-yy)^2))
write.csv(amres, file.path(OUT, "alphamissense_matched621.csv"), row.names=FALSE)
cat("AM matched621: AUC", round(auc_am,4), "Sens", round(sens_am,4), "Spec", round(spec_am,4), "\n")

## Paired six vs seven: per seed AUC differences
ps <- per_fold %>% group_by(model, seed) %>% summarise(auc=mean(auc), pr_auc=mean(pr_auc), .groups="drop")
for (cohort in c("brca630","pangene797","matched621")) {
  a6 <- ps %>% filter(model==paste0(cohort,"_six")); a7 <- ps %>% filter(model==paste0(cohort,"_seven"))
  dd <- merge(a6,a7,by="seed",suffixes=c("_six","_seven"))
  d_auc <- dd$auc_seven - dd$auc_six
  cat(sprintf("%s AUC diff (seven-six): mean %.4f sd %.4f range [%.4f, %.4f]\n", cohort, mean(d_auc), sd(d_auc), min(d_auc), max(d_auc)))
  write.csv(data.frame(cohort=cohort, metric="auc", diff=d_auc), file.path(OUT, paste0("paired_diff_",cohort,".csv")), row.names=FALSE)
}
