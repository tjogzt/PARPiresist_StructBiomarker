## Generate Fig 6 VUS panels + Fig 4B/4C
library(ggplot2); library(dplyr); library(reshape2)
setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
.HALF_W <- 85/25.4; .BASE_FS <- 7; mm2inch <- function(mm) mm/25.4
.sci_theme <- theme_minimal(base_size=.BASE_FS) + theme(
  axis.text=element_text(size=.BASE_FS), axis.title=element_text(size=.BASE_FS),
  legend.text=element_text(size=.BASE_FS), legend.title=element_text(size=.BASE_FS,face="bold"),
  legend.key.size=unit(3,"mm"), plot.margin=margin(5,5,5,5,unit="pt"),
  axis.line=element_line(linewidth=0.3), axis.ticks=element_line(linewidth=0.3),
  panel.grid.major=element_line(linewidth=0.2), panel.grid.minor=element_blank())

vus <- read.csv("results/vus_predictions_clean.csv")
cat(sprintf("VUS: %d rows\n", nrow(vus)))

# Fig 6A: Prediction distribution
p6a <- ggplot(vus, aes(x=Pred_Prob)) +
  geom_histogram(bins=50, fill="#2c7bb6", color="white", linewidth=0.2) +
  geom_vline(xintercept=0.5, linetype="dashed", color="red", linewidth=0.3) +
  annotate("text", x=0.85, y=200, label=sprintf("High: %d VUS", sum(vus$Confidence=="High")), size=2.5, hjust=0) +
  labs(x="Predicted Pathogenicity Probability", y="Count") + .sci_theme
cairo_pdf(file.path(out_dir,"Fig6A_VUS_Distribution.pdf"), width=.HALF_W, height=mm2inch(65))
print(p6a); dev.off()
cat("  6A done.\n")

# Fig 6B: High-confidence domain decomposition
vus_high <- vus[vus$Confidence=="High",]
cat(sprintf("  High-conf VUS: %d\n", nrow(vus_high)))
dom_counts <- sort(table(vus_high$Domain), decreasing=TRUE)
dom_df <- data.frame(Domain=names(dom_counts), Count=as.numeric(dom_counts))
dom_df <- dom_df[dom_df$Count>=5,]
dom_df$Domain <- factor(dom_df$Domain, levels=dom_df$Domain)
p6b <- ggplot(dom_df, aes(x=Domain, y=Count, fill=Domain)) +
  geom_bar(stat="identity", width=0.7) +
  scale_fill_manual(values=colorRampPalette(c("#2c7bb6","#fdae61","#d7191c","#1b7837","#762a83"))(nrow(dom_df))) +
  labs(x="Protein Domain", y="High-Confidence VUS") +
  .sci_theme + theme(axis.text.x=element_text(angle=45,hjust=1), legend.position="none")
cairo_pdf(file.path(out_dir,"Fig6B_VUS_Domain.pdf"), width=.HALF_W, height=mm2inch(65))
print(p6b); dev.off()
cat("  6B done.\n")

# Fig 6C: BLOSUM62 vs Prediction Probability
p6c <- ggplot(vus, aes(x=BLOSUM62, y=Pred_Prob, color=Domain)) +
  geom_point(alpha=0.4, size=1.5) +
  geom_hline(yintercept=0.5, linetype="dashed", color="red", linewidth=0.3) +
  geom_vline(xintercept=c(-2,-1,0), linetype="dotted", color="gray60", linewidth=0.2) +
  labs(x="BLOSUM62 Score", y="Predicted Probability") +
  .sci_theme + guides(color=guide_legend(ncol=2, override.aes=list(size=2)))
cairo_pdf(file.path(out_dir,"Fig6C_BLOSUM62_vs_Prob.pdf"), width=.HALF_W, height=mm2inch(65))
print(p6c); dev.off()
cat("  6C done.\n")

# Fig 4B: Effect size comparison across domains
pangene <- read.csv("data/processed/features_pangene.csv")
for(col in c("BLOSUM62","Grantham","Combined_score","Domain_importance","Label")) {
  pangene[[col]] <- as.numeric(pangene[[col]])
}
pangene <- pangene[complete.cases(pangene[,c("BLOSUM62","Grantham","Domain_importance","Label")]),]
brca <- pangene[pangene$Gene %in% c("BRCA1","BRCA2"),]
compute_d <- function(pv,bv) {
  if(length(pv)<3||length(bv)<3) return(NA)
  (mean(pv)-mean(bv))/sqrt((var(pv)+var(bv))/2)
}

domains <- c("DBD","BRCT1","BRCT2","BRC","RING","Other")
eff_df <- data.frame()
for(dom in domains) {
  d_mask <- if(dom=="Other") brca$Domain_importance==0 else grepl(dom, brca$Domain, ignore.case=TRUE)
  if(sum(d_mask)<10) next
  dv <- brca[d_mask,]; pv <- dv[dv$Label==1,]; bv <- dv[dv$Label==0,]
  eff_df <- rbind(eff_df, data.frame(
    Domain=dom,
    BLOSUM62=compute_d(as.numeric(pv$BLOSUM62), as.numeric(bv$BLOSUM62)),
    Grantham=compute_d(as.numeric(pv$Grantham), as.numeric(bv$Grantham)),
    Combined=compute_d(as.numeric(pv$Combined_score), as.numeric(bv$Combined_score)),
    Domain_imp=compute_d(as.numeric(pv$Domain_importance), as.numeric(bv$Domain_importance))))
}

eff_melt <- melt(eff_df, id.vars="Domain", variable.name="Feature", value.name="Cohens_d")
eff_melt <- eff_melt[!is.na(eff_melt$Cohens_d),]

p4b <- ggplot(eff_melt, aes(x=Domain, y=Cohens_d, fill=Feature)) +
  geom_bar(stat="identity", position=position_dodge(0.8), width=0.7) +
  scale_fill_manual(values=c("BLOSUM62"="#2c7bb6","Grantham"="#fdae61","Combined"="#1b7837","Domain_imp"="#d7191c")) +
  geom_hline(yintercept=c(0.2,0.5,0.8), linetype=c(3,2,3), color=c("gray70","gray50","gray70"), linewidth=0.3) +
  labs(x="Domain", y="Cohen d") +
  .sci_theme + theme(axis.text.x=element_text(angle=30,hjust=1))
cairo_pdf(file.path(out_dir,"Fig4B_EffectSize_Comparison.pdf"), width=.HALF_W*1.5, height=mm2inch(70))
print(p4b); dev.off()
cat("  4B done.\n")

# Fig 4C: Feature ranking by mean absolute d
feat_ranks <- data.frame(
  Feature=c("BLOSUM62","Grantham","Combined","Domain_imp"),
  Mean_abs_d=c(mean(abs(eff_df$BLOSUM62),na.rm=TRUE), mean(abs(eff_df$Grantham),na.rm=TRUE),
               mean(abs(eff_df$Combined),na.rm=TRUE), mean(abs(eff_df$Domain_imp),na.rm=TRUE)))
feat_ranks <- feat_ranks[order(feat_ranks$Mean_abs_d, decreasing=TRUE),]
feat_ranks$Feature <- factor(feat_ranks$Feature, levels=feat_ranks$Feature)

p4c <- ggplot(feat_ranks, aes(x=Feature, y=Mean_abs_d, fill=Feature)) +
  geom_bar(stat="identity", width=0.6) +
  scale_fill_manual(values=c("BLOSUM62"="#2c7bb6","Grantham"="#fdae61","Combined"="#1b7837","Domain_imp"="#d7191c")) +
  labs(x="Feature", y="Mean abs(Cohen d) across domains") +
  .sci_theme + theme(legend.position="none")
cairo_pdf(file.path(out_dir,"Fig4C_Feature_Ranking.pdf"), width=.HALF_W*0.8, height=mm2inch(60))
print(p4c); dev.off()
cat("  4C done.\n")

cat("=== All Fig 6 + Fig 4B/4C done ===\n")
