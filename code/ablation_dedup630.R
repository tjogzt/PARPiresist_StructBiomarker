## feature-group ablation on dedup 630, position-grouped CV, 30 seeds
suppressMessages({library(xgboost); library(pROC); library(dplyr)})
setwd(Sys.getenv("PROJECT_ROOT", "."))
OUT <- "results/dedup_v1_rerun"
b <- read.csv("data/processed/dedup_v1/features_brca_dedup_v1.csv")
SEEDS <- c(49,1:29)
F6 <- c("BLOSUM62","Grantham","Combined_score","Domain_importance","In_functional_domain","Is_PPI_interface")
make_fold <- function(d, seed) { set.seed(seed); pos <- paste(d$Gene,d$Position,sep=":"); groups <- unique(pos); lab <- sapply(groups, function(p) round(mean(d$Label[pos==p]))); gf <- rep(NA,length(groups)); for (l in sort(unique(lab))) { gi <- which(lab==l); gi <- gi[sample(length(gi))]; gf[gi] <- rep(1:5,length.out=length(gi)) }; names(gf) <- groups; gf[pos] }
cv_auc <- function(d, cols, seed) { fold <- make_fold(d,seed); X<-as.matrix(d[,cols]); y<-d$Label; r<-c(); for (k in 1:5) { tr<-which(fold!=k); te<-which(fold==k); m<-xgb.train(list(objective="binary:logistic",eval_metric="auc",max_depth=4,eta=0.05,subsample=0.8,colsample_bytree=0.8,nthread=2), xgb.DMatrix(X[tr,],label=y[tr]), nrounds=100, verbose=0); pr<-predict(m,xgb.DMatrix(X[te,])); r<-c(r, as.numeric(pROC::auc(pROC::roc(y[te],pr,quiet=TRUE)))) }; mean(r) }
models <- list(
  six_full = F6,
  drop_BLOSUM62 = setdiff(F6,"BLOSUM62"),
  drop_Grantham = setdiff(F6,"Grantham"),
  drop_Combined = setdiff(F6,"Combined_score"),
  drop_DomainImp = setdiff(F6,"Domain_importance"),
  drop_InDomain = setdiff(F6,"In_functional_domain"),
  drop_PPI = setdiff(F6,"Is_PPI_interface"),
  drop_sequence_group = c("Domain_importance","In_functional_domain","Is_PPI_interface"),
  drop_domain_group = c("BLOSUM62","Grantham","Combined_score","Is_PPI_interface"),
  keep_sequence_only = c("BLOSUM62","Grantham","Combined_score")
)
out <- data.frame()
for (nm in names(models)) {
  aucs <- sapply(SEEDS, function(s) cv_auc(b, models[[nm]], s))
  out <- rbind(out, data.frame(model=nm, n_features=length(models[[nm]]), auc_mean=mean(aucs), auc_sd=sd(aucs), auc_lo=quantile(aucs,.025), auc_hi=quantile(aucs,.975)))
  cat(sprintf("%-22s AUC %.4f (sd %.4f)\n", nm, mean(aucs), sd(aucs))); flush.console()
}
write.csv(out, file.path(OUT,"ablation_630.csv"), row.names=FALSE)
