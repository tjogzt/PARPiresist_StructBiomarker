#!/usr/bin/env Rscript
## Dedup v1 pan-gene subgroup repeated CV: ATM-only and pooled non-BRCA (8 genes), six and seven features.
## Also verifies all-797/BRCA-630 against the already saved cv_summary_all and makes a combined breakdown.
suppressMessages({library(xgboost); library(pROC); library(PRROC); library(dplyr)})
set.seed(1)
F6 <- c("BLOSUM62","Grantham","Combined_score","Domain_importance","In_functional_domain","Is_PPI_interface")
F7 <- c(F6,"Review_score")
SEEDS <- c(49,1:29)

make_fold <- function(d, seed) {
  set.seed(seed); pos <- paste(d$Gene,d$Position,sep=":"); groups <- unique(pos)
  lab <- sapply(groups,function(p) round(mean(d$Label[pos==p]))); gf <- rep(NA_integer_,length(groups))
  for (l in sort(unique(lab))) { gi <- which(lab==l); gi <- gi[sample(length(gi))]; gf[gi] <- rep(1:5,length.out=length(gi)) }
  names(gf) <- groups; gf[pos]
}
cv_once <- function(d, cols, seed) {
  fold <- make_fold(d, seed); y <- d$Label; X <- as.matrix(d[,cols])
  p <- list(objective="binary:logistic", eval_metric="auc", max_depth=4, eta=.05, subsample=.8,
            colsample_bytree=.8, nthread=2)
  res <- list(); preds <- rep(NA_real_, nrow(d))
  for (k in 1:5) {
    tr <- which(fold!=k); te <- which(fold==k)
    m <- xgb.train(p, xgb.DMatrix(X[tr,],label=y[tr]), nrounds=100, verbose=0)
    pr <- predict(m, xgb.DMatrix(X[te,])); preds[te] <- pr; yy <- y[te]
    aucv <- as.numeric(pROC::auc(pROC::roc(yy,pr,quiet=TRUE)))
    pr_auc <- PRROC::pr.curve(scores.class0=pr[yy==1],scores.class1=pr[yy==0],curve=FALSE)$auc.integral
    pc <- as.integer(pr>.5)
    sens <- sum(pc==1 & yy==1)/sum(yy==1); spec <- sum(pc==0 & yy==0)/sum(yy==0)
    res[[k]] <- data.frame(fold=k,auc=aucv,pr_auc=pr_auc,sensitivity=sens,specificity=spec,
      balanced_acc=(sens+spec)/2,brier=mean((pr-yy)^2),accuracy=mean(pc==yy))
  }
  r <- bind_rows(res); r$seed <- seed
  r$pooled_auc <- as.numeric(pROC::auc(pROC::roc(y,preds,quiet=TRUE)))
  r$pooled_pr_auc <- PRROC::pr.curve(scores.class0=preds[y==1],scores.class1=preds[y==0],curve=FALSE)$auc.integral
  r
}
summarize <- function(d, cols, tag) {
  per <- do.call(rbind,lapply(SEEDS,function(s){ r <- cv_once(d,cols,s); r$model <- tag; r }))
  ps <- per %>% group_by(model,seed) %>% summarise(auc=mean(auc),pr_auc=mean(pr_auc),
    sensitivity=mean(sensitivity),specificity=mean(specificity),balanced_acc=mean(balanced_acc),
    brier=mean(brier),accuracy=mean(accuracy),pooled_auc=first(pooled_auc),.groups="drop")
  sm <- ps %>% summarise(across(c(auc,pr_auc,sensitivity,specificity,balanced_acc,brier,accuracy,pooled_auc),
        list(mean=mean,sd=sd,lo=~quantile(.,.025),hi=~quantile(.,.975))))
  list(per=per, per_seed=ps, summary=sm)
}

b <- read.csv("data/processed/dedup_v1/features_brca_dedup_v1.csv")
p <- read.csv("data/processed/dedup_v1/features_pangene_dedup_v1.csv")
stopifnot(nrow(b)==630,nrow(p)==797)
non <- p[!p$Gene %in% c("BRCA1","BRCA2"),]
atm <- p[p$Gene=="ATM",]
stopifnot(nrow(non)==167,nrow(atm)==99,sum(atm$Label)==67)
sets <- list("ATM only"=atm,"Pooled non-BRCA (8 genes)"=non)
out <- list(); per_all <- list()
for (nm in names(sets)) for (tag in c("six","seven")) {
  cols <- if (tag=="six") F6 else F7; label <- paste0(ifelse(nm=="ATM only","atm99","nonbrca167"),"_",tag)
  cat("running",label,"\n"); flush.console(); x <- summarize(sets[[nm]],cols,label)
  out[[label]] <- x$summary; per_all[[label]] <- x$per
}
# combine existing BRCA630 and pangene797 six/seven from saved outputs, to form full 8-row breakdown
s_all <- read.csv("results/dedup_v1_rerun/cv_summary_all.csv")
keep <- s_all[s_all$model %in% c("brca630_six","brca630_seven","pangene797_six","pangene797_seven"),]
sub_s <- do.call(rbind,out)
sub_s$model <- rownames(sub_s)
# normalise summary columns to easy table format
mk <- function(df) data.frame(model=df$model,n=ifelse(grepl("atm99|brca630",df$model),ifelse(grepl("atm99",df$model),99,630),NA),
  auc_mean=df$auc_mean,auc_sd=df$auc_sd,auc_lo=df$auc_lo,auc_hi=df$auc_hi,pr_auc_mean=df$pr_auc_mean,pr_auc_sd=df$pr_auc_sd,
  sensitivity_mean=df$sensitivity_mean,sensitivity_sd=df$sensitivity_sd,specificity_mean=df$specificity_mean,specificity_sd=df$specificity_sd,
  balanced_acc_mean=df$balanced_acc_mean,balanced_acc_sd=df$balanced_acc_sd,brier_mean=df$brier_mean,brier_sd=df$brier_sd,
  accuracy_mean=df$accuracy_mean,accuracy_sd=df$accuracy_sd, stringsAsFactors=FALSE)
all_sum <- rbind(mk(keep), mk(sub_s))
# set n correctly
all_sum$n[grepl("brca630",all_sum$model)] <- 630
all_sum$n[grepl("pangene797",all_sum$model)] <- 797
all_sum$n[grepl("atm99",all_sum$model)] <- 99
all_sum$n[grepl("nonbrca167",all_sum$model)] <- 167
write.csv(all_sum,"results/dedup_v1_rerun/pangene_breakdown_summary.csv",row.names=FALSE)
perfold <- rbind(do.call(rbind,per_all), read.csv("results/dedup_v1_rerun/cv_per_fold_all.csv") %>% filter(model %in% c("brca630_six","brca630_seven","pangene797_six","pangene797_seven")))
write.csv(perfold,"results/dedup_v1_rerun/pangene_breakdown_per_fold.csv",row.names=FALSE)
seedmean <- perfold %>% group_by(model,seed) %>% summarise(auc=mean(auc),sensitivity=mean(sensitivity),specificity=mean(specificity),brier=mean(brier),.groups="drop")
write.csv(seedmean,"results/dedup_v1_rerun/pangene_breakdown_seed_means.csv",row.names=FALSE)
print(all_sum[,c("model","n","auc_mean","auc_sd","sensitivity_mean","specificity_mean")], row.names=FALSE)

# Feature importance of the primary six-feature all-797 model, and alternative seven-feature, for text.
set.seed(49); m6 <- xgb.train(list(objective="binary:logistic",eval_metric="auc",max_depth=4,eta=.05,subsample=.8,colsample_bytree=.8,nthread=2),
  xgb.DMatrix(as.matrix(p[,F6]),label=p$Label),nrounds=100,verbose=0)
imp6 <- xgb.importance(feature_names=F6,model=m6); imp6$Gain_pct <- imp6$Gain*100
write.csv(imp6,"results/dedup_v1_rerun/pangene797_six_feature_importance.csv",row.names=FALSE)
print(imp6[,c("Feature","Gain_pct")],row.names=FALSE)
