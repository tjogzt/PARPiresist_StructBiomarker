#!/usr/bin/env Rscript
## Revised Figure 4 for dedup v1: six-feature 630 primary model.
suppressMessages({library(ggplot2); library(patchwork); library(pROC); library(dplyr); library(scales)})
th <- theme_classic(base_size=8) + theme(
  plot.tag=element_text(face="bold",size=10),
  axis.title=element_text(size=8), axis.text=element_text(size=7),
  legend.text=element_text(size=6.5), legend.title=element_text(size=7),
  plot.title=element_text(size=8.5,face="bold"),
  plot.margin=margin(4,8,4,4))

## panel a: seed-49 OOF ROC
oof <- read.csv("results/dedup_v1_rerun/brca630_six_oof_seed49.csv")
r <- roc(oof$Label, oof$oof_prob, quiet=TRUE)
rocdf <- data.frame(fpr=1-r$specificities, tpr=r$sensitivities)
p1 <- ggplot(rocdf,aes(fpr,tpr)) + geom_abline(linetype=2,colour="grey70",linewidth=.4) +
  geom_path(colour="#B33A3A",linewidth=.8) + coord_equal(xlim=c(0,1),ylim=c(0,1)) +
  scale_x_continuous(breaks=seq(0,1,.25)) + scale_y_continuous(breaks=seq(0,1,.25)) +
  labs(x="1 − specificity", y="Sensitivity", title="ROC (seed-49 out-of-fold)") +
  annotate("text",x=.62,y=.24,label=sprintf("AUC = %.3f",as.numeric(auc(r))),colour="#B33A3A",size=2.8) + th

## panel b: seed-level AUC for six primary and seven sensitivity
pf <- read.csv("results/dedup_v1_rerun/cv_per_fold_all.csv") %>% filter(model %in% c("brca630_six","brca630_seven"))
sm <- pf %>% group_by(model,seed) %>% summarise(auc=mean(auc),.groups="drop") %>% mutate(model_lab=factor(recode(model,brca630_six="Six (primary)",brca630_seven="Seven (+Review_score)"),levels=c("Six (primary)","Seven (+Review_score)")))
p2 <- ggplot(sm,aes(model_lab,auc,fill=model_lab)) + geom_boxplot(width=.48,outlier.shape=NA,alpha=.3,linewidth=.35) +
  geom_jitter(width=.09,height=0,size=.8,alpha=.7) +
  scale_fill_manual(values=c("Six (primary)"="#2C7FB8","Seven (+Review_score)"="#7F7F7F"),guide="none") +
  scale_y_continuous(limits=c(.852,.897),breaks=seq(.86,.89,.01),oob=scales::squish) +
  labs(x=NULL,y="Mean fold AUC per seed",title="30 repeated CV seeds") +
  annotate("text",x=1,y=.8915,label="0.870 ± 0.006",size=2.7) +
  annotate("text",x=2,y=.8915,label="0.879 ± 0.007",size=2.7) + th + theme(axis.text.x=element_text(size=7))

## panel c: six-feature importance gain
imp <- read.csv("results/dedup_v1_rerun/brca630_six_feature_importance.csv")
labmap3 <- c(BLOSUM62="BLOSUM62",Grantham="Grantham distance",Combined_score="Combined score",Domain_importance="Domain importance",In_functional_domain="In functional domain",Is_PPI_interface="PPI interface")
imp$FeatureLabel <- factor(unname(labmap3[imp$Feature]),levels=unname(labmap3[imp$Feature][order(imp$Gain_pct)]))
imp$Class <- c("Sequence","Sequence","Sequence","Domain annotation","Domain annotation","Interface")[match(imp$Feature,c("BLOSUM62","Grantham","Combined_score","Domain_importance","In_functional_domain","Is_PPI_interface"))]
imp$lab <- sprintf("%.1f%%",imp$Gain_pct)
p3 <- ggplot(imp,aes(Gain_pct,FeatureLabel,fill=Class)) + geom_col(width=.65) +
  geom_text(aes(label=lab),hjust=-0.12,size=2.7) +
  scale_fill_manual(values=c("Sequence"="#2C7FB8","Domain annotation"="#C9473C","Interface"="#D79B2E")) +
  scale_x_continuous(expand=expansion(mult=c(0,.18)),breaks=c(0,10,20,30,40)) +
  labs(x="Feature importance (gain, %)",y=NULL,title="Feature importance (six-feature model)",fill="Feature class") +
  th + theme(legend.position="bottom",legend.direction="horizontal")

## panel d: leave-one-out ablation
ab <- read.csv("results/dedup_v1_rerun/ablation_630.csv")
labmap <- c(six_full="Six-feature (full)", drop_BLOSUM62="−BLOSUM62", drop_Grantham="−Grantham",
 drop_Combined="−Combined score", drop_DomainImp="−Domain importance", drop_InDomain="−In-functional domain",
 drop_PPI="−PPI interface", drop_sequence_group="−Sequence group (n=3)", drop_domain_group="−Domain group (n=4)",
 keep_sequence_only="Sequence only (n=3)")
ab$Model <- factor(labmap[ab$model],levels=rev(labmap[c("six_full","drop_BLOSUM62","drop_Grantham","drop_Combined","drop_DomainImp","drop_InDomain","drop_PPI","drop_sequence_group","drop_domain_group","keep_sequence_only")]))
p4 <- ggplot(ab,aes(auc_mean,Model)) + geom_point(size=1.5,colour="#333333") +
  geom_errorbarh(aes(xmin=auc_lo,xmax=auc_hi),height=.25,linewidth=.35,colour="#777777") +
  geom_text(aes(label=sprintf("%.2f",auc_mean)),hjust=-.3,size=2.5) +
  scale_x_continuous(limits=c(.685,.89),breaks=seq(.70,.85,.05),oob=scales::squish) +
  labs(x="AUC (mean ± 95% seed quantile)",y=NULL,title="Ablation of the six-feature model") +
  th + theme(axis.text.y=element_text(size=6.5))

fig <- (p1 | p2) / (p3 | p4) + plot_layout(heights=c(1,1.05)) + plot_annotation(tag_levels="a", theme=theme(plot.margin=margin(0,0,0,0)))
ggsave("submission_preparation/my_manuscript/figures_final/Figure4_ML_model.pdf",fig,width=7.3,height=5.7,device=cairo_pdf)
ggsave("/tmp/p0_dedup_fig4_preview.png",fig,width=7.3,height=5.7,dpi=180)
cat("wrote Figure4_ML_model.pdf\n")
