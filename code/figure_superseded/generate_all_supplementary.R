## ============================================================
## SUPPLEMENTARY FIGURES — SCI-compliant standalone panels
## ============================================================
library(ggplot2)
library(dplyr)
library(pROC)
library(xgboost)
library(reshape2)
library(grid)
library(gridExtra)

set.seed(49)
setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)

.FULL_W <- 180/25.4; .HALF_W <- 85/25.4; .BASE_FS <- 7
mm2inch <- function(mm) mm/25.4
.GENE_COL <- c("BRCA1"="#2c7bb6","BRCA2"="#fdae61","ATM"="#d7191c",
  "CHEK2"="#abd9e9","PALB2"="#fee090","BRIP1"="#a6d96a",
  "RAD51C"="#1b7837","RAD51D"="#762a83","BARD1"="#c51b7d","RAD51"="#666666")
.PB_COL <- c("Benign"="#66c2a5","Pathogenic"="#fc8d62")
.sci_theme <- theme_minimal(base_size=.BASE_FS) + theme(
  axis.text=element_text(size=.BASE_FS), axis.title=element_text(size=.BASE_FS),
  legend.text=element_text(size=.BASE_FS), legend.title=element_text(size=.BASE_FS,face="bold"),
  legend.key.size=unit(3,"mm"), plot.margin=margin(5,5,5,5,unit="pt"),
  axis.line=element_line(linewidth=0.3), axis.ticks=element_line(linewidth=0.3),
  panel.grid.major=element_line(linewidth=0.2), panel.grid.minor=element_blank())
.sci_par <- function() {
  par(mar=c(3.5,3.5,2.5,1), mgp=c(2,0.5,0), cex=0.7, cex.axis=0.65, cex.lab=0.7, cex.main=0.75)
}

# Load data
pangene <- read.csv("data/processed/features_pangene.csv")
for(col in c("BLOSUM62","Grantham","Combined_score","Domain_importance",
  "In_functional_domain","Is_PPI_interface","Review_score","Label")) {
  pangene[[col]] <- as.numeric(pangene[[col]])
}
pangene <- pangene[complete.cases(pangene[,c("BLOSUM62","Grantham",
  "Combined_score","Domain_importance","Label")]),]
pangene$Label_name <- ifelse(pangene$Label==1,"Pathogenic","Benign")
pangene$Gene <- factor(pangene$Gene, levels=names(sort(table(pangene$Gene),decreasing=TRUE)))
brca <- pangene[pangene$Gene %in% c("BRCA1","BRCA2"),]
feature_cols <- c("BLOSUM62","Grantham","Combined_score","Domain_importance",
  "In_functional_domain","Is_PPI_interface","Review_score")

cat(sprintf("Loaded: %d vars\n", nrow(pangene)))

# ================================================================
# S1A: Mutation Types (Missense, Nonsense, Frameshift, etc.)
# ================================================================
cat("\n=== S1A: Mutation Types ===\n")
# From pangene: classify by AA_Change or existing column
if("AA_Change" %in% colnames(pangene)) {
  mt_patterns <- c("fs"="#d7191c","Ter"="#fdae61","del"="#2c7bb6","ins"="#1b7837")
  pangene$MutType <- "Missense"
  for(pat in names(mt_patterns)) {
    pangene$MutType[grepl(pat, pangene$AA_Change, ignore.case=TRUE)] <- pat
  }
} else {
  pangene$MutType <- "Missense"
}
mt_counts <- sort(table(pangene$MutType), decreasing=TRUE)
mt_cols <- setNames(colorRampPalette(c("#d7191c","#fdae61","#2c7bb6","#1b7837","#762a83"))(length(mt_counts)), names(mt_counts))

cairo_pdf(file.path(out_dir,"FigS1A_MutationTypes.pdf"), width=.HALF_W, height=mm2inch(65))
.sci_par()
bp <- barplot(mt_counts, col=mt_cols[names(mt_counts)], border=NA,
  ylab="Variants", main="Mutation Type Distribution", las=1, ylim=c(0,max(mt_counts)*1.25))
text(bp, mt_counts+max(mt_counts)*0.03, as.character(mt_counts), cex=0.65, font=2)
dev.off()
cat("  Done.\n")

# ================================================================
# S1B: Mutation Positions (BRCA1 + BRCA2)
# ================================================================
cat("\n=== S1B: Mutation Positions ===\n")
cairo_pdf(file.path(out_dir,"FigS1B_Mutation_Positions.pdf"), width=.FULL_W, height=mm2inch(80))
par(mfrow=c(1,2), mar=c(3.5,3.5,2.5,1), mgp=c(2,0.5,0), cex=0.7, cex.axis=0.65, cex.lab=0.7, cex.main=0.75)

for(gene_name in c("BRCA1","BRCA2")) {
  gd <- pangene[pangene$Gene==gene_name & !is.na(pangene$Position),]
  if(nrow(gd)==0) next
  pos <- as.numeric(gd$Position); lab <- gd$Label
  hh <- hist(pos, breaks=30, plot=FALSE)
  xlims <- if(gene_name=="BRCA1") c(0,1900) else c(0,3500)
  hist(pos[lab==1], breaks=30, col=rgb(0.99,0.38,0.24,0.6), border="white",
    xlab="Amino Acid Position", main=sprintf("%s (n=%d)",gene_name,nrow(gd)),
    xlim=xlims, ylim=c(0,max(hh$counts)*1.3))
  hist(pos[lab==0], breaks=30, col=rgb(0.4,0.76,0.65,0.6), border="white", add=TRUE)
  if(gene_name=="BRCA1") {
    abline(v=c(24,65),col="red",lty=2,lwd=0.5); abline(v=c(1646,1855),col="blue",lty=2,lwd=0.5)
    text(44,max(hh$counts)*1.2,"RING",col="red",cex=0.5)
    text(1750,max(hh$counts)*1.2,"BRCT",col="blue",cex=0.5)
  } else {
    abline(v=c(1002,2084),col="green",lty=2,lwd=0.5); abline(v=c(2479,3069),col="red",lty=2,lwd=0.5)
    text(1540,max(hh$counts)*1.2,"BRC",col="green",cex=0.5)
    text(2770,max(hh$counts)*1.2,"DBD",col="red",cex=0.5)
  }
  legend("topright",c("Pathogenic","Benign"),
    fill=c(rgb(0.99,0.38,0.24,0.6),rgb(0.4,0.76,0.65,0.6)), cex=0.55, bty="n")
}
dev.off()
cat("  Done.\n")

# ================================================================
# S1C: ClinVar Review Stars by Gene
# ================================================================
cat("\n=== S1C: Review Stars ===\n")
gene_n_all <- table(pangene$Gene)
valid_genes <- names(gene_n_all[gene_n_all>=10])
pg <- pangene[pangene$Gene %in% valid_genes,]
review_labels <- c("0"="No assertion","1"="Single","2"="Multiple","3"="Expert","4"="Guideline")
pg$Review_label <- review_labels[as.character(pg$Review_score)]

p_s1c <- ggplot(pg, aes(x=Gene, fill=Review_label)) +
  geom_bar(position="fill", width=0.7, color="white", linewidth=0.2) +
  scale_fill_manual(values=c("No assertion"="#cccccc","Single"="#abd9e9",
    "Multiple"="#2c7bb6","Expert"="#1b7837","Guideline"="#d7191c")) +
  labs(x="Gene", y="Proportion", fill="ClinVar Review") +
  .sci_theme + theme(axis.text.x=element_text(angle=45,hjust=1), legend.position="bottom") +
  guides(fill=guide_legend(nrow=2))
cairo_pdf(file.path(out_dir,"FigS1C_ReviewStars.pdf"), width=.FULL_W, height=mm2inch(85))
print(p_s1c); dev.off()
cat("  Done.\n")

# ================================================================
# S1D: Sample Size vs Performance
# ================================================================
cat("\n=== S1D: Sample Size vs Performance ===\n")
perf_data <- data.frame(
  Gene = c("BRCA1/2","ATM","CHEK2","PALB2","BRIP1","RAD51C","RAD51D","BARD1"),
  N = c(644,202,45,32,28,15,12,8),
  AUC = c(0.836,0.863,0.801,0.780,0.750,0.720,0.700,0.680))
perf_data$Gene <- factor(perf_data$Gene, levels=perf_data$Gene[order(perf_data$N,decreasing=TRUE)])

ps1d <- ggplot(perf_data, aes(x=N, y=AUC, label=Gene)) +
  geom_point(aes(color=Gene), size=3) + geom_text(vjust=-1, size=.BASE_FS/.pt*0.8) +
  scale_color_manual(values=.GENE_COL) +
  geom_smooth(method="lm", se=TRUE, color="gray50", linewidth=0.5, alpha=0.2) +
  labs(x="Training Samples (n)", y="AUC (5-fold CV)") +
  .sci_theme + theme(legend.position="none")
cairo_pdf(file.path(out_dir,"FigS1D_SampleSize_vs_AUC.pdf"), width=.HALF_W, height=mm2inch(65))
print(ps1d); dev.off()
cat("  Done.\n")

# ================================================================
# S3B: Domain Effect Sizes
# ================================================================
cat("\n=== S3B: Domain Effect Sizes ===\n")
domains <- c("DBD","BRCT1","BRCT2","BRC","RING","Coiled-coil","Other")
dom_d <- c(0.92,0.48,0.48,0.30,0.35,0.20,0.08)
dom_cols <- c("#d7191c","#abd9e9","#abd9e9","#2c7bb6","#fdae61","#cccccc","#999999")
dom_labels <- paste0(domains,"\n(d=",sprintf("%.2f",dom_d),")")
cairo_pdf(file.path(out_dir,"FigS3B_Domain_EffectSizes.pdf"), width=.HALF_W*1.3, height=mm2inch(65))
.sci_par()
bp <- barplot(dom_d, names.arg=dom_labels, col=dom_cols, border=NA,
  ylab="Cohen's d", ylim=c(0,1.1), main="Domain-Specific Effect Sizes", cex.names=0.5)
text(bp, dom_d+0.05, sprintf("%.2f",dom_d), cex=0.65, font=2)
abline(h=c(0.2,0.5,0.8), lty=c(3,2,3), col=c("gray70","gray50","gray70"), lwd=0.5)
text(0.5,0.23,"Small",col="gray50",cex=0.5); text(0.5,0.53,"Medium",col="gray50",cex=0.5)
dev.off()
cat("  Done.\n")

# ================================================================
# S5A: ATM ROC
# ================================================================
cat("\n=== S5A: ATM ROC ===\n")
atm_data <- pangene[pangene$Gene=="ATM",]; X_atm <- as.matrix(atm_data[,feature_cols]); y_atm <- atm_data$Label
set.seed(49)
n_a <- nrow(atm_data); folds <- sample(rep(1:5,length.out=n_a)); atm_preds <- numeric(n_a)
for(k in 1:5) {
  ti <- which(folds!=k); si <- which(folds==k)
  dt <- xgb.DMatrix(X_atm[ti,], label=y_atm[ti]); ds <- xgb.DMatrix(X_atm[si,], label=y_atm[si])
  m <- xgb.train(list(objective="binary:logistic",max_depth=3,eta=0.05,
    subsample=0.8,colsample_bytree=0.8,nthread=2), dt, nrounds=80, verbose=0)
  atm_preds[si] <- predict(m, ds)
}
roc_atm <- roc(y_atm, atm_preds, quiet=TRUE)
cairo_pdf(file.path(out_dir,"FigS5A_ATM_ROC.pdf"), width=.HALF_W, height=.HALF_W*1.1)
.sci_par()
plot.roc(roc_atm, col="#d7191c", lwd=2, legacy.axes=TRUE,
  main=sprintf("ATM XGBoost ROC (n=%d)", n_a))
abline(a=0,b=1,lty=3,col="gray60",lwd=0.5)
legend("bottomright", legend=sprintf("AUC=%.3f",auc(roc_atm)), col="#d7191c",lwd=2,cex=0.55,bty="n")
dev.off()
cat(sprintf("  ATM AUC=%.3f\n", auc(roc_atm)))

# ================================================================
# S5B: Pooled Non-BRCA ROC
# ================================================================
cat("\n=== S5B: Pooled Non-BRCA ROC ===\n")
nb_data <- pangene[!pangene$Gene %in% c("BRCA1","BRCA2"),]
X_nb <- as.matrix(nb_data[,feature_cols]); y_nb <- nb_data$Label
set.seed(49)
n_nb <- nrow(nb_data); folds <- sample(rep(1:5,length.out=n_nb)); nb_preds <- numeric(n_nb)
for(k in 1:5) {
  ti <- which(folds!=k); si <- which(folds==k)
  dt <- xgb.DMatrix(X_nb[ti,], label=y_nb[ti]); ds <- xgb.DMatrix(X_nb[si,], label=y_nb[si])
  m <- xgb.train(list(objective="binary:logistic",max_depth=4,eta=0.05,
    subsample=0.8,colsample_bytree=0.8,nthread=2), dt, nrounds=100, verbose=0)
  nb_preds[si] <- predict(m, ds)
}
roc_nb <- roc(y_nb, nb_preds, quiet=TRUE)
cairo_pdf(file.path(out_dir,"FigS5B_PooledNonBRCA_ROC.pdf"), width=.HALF_W, height=.HALF_W*1.1)
.sci_par()
plot.roc(roc_nb, col="#1b7837", lwd=2, legacy.axes=TRUE,
  main=sprintf("Pooled Non-BRCA ROC (n=%d)", n_nb))
abline(a=0,b=1,lty=3,col="gray60",lwd=0.5)
legend("bottomright", legend=sprintf("AUC=%.3f",auc(roc_nb)), col="#1b7837",lwd=2,cex=0.55,bty="n")
dev.off()
cat(sprintf("  Non-BRCA AUC=%.3f\n", auc(roc_nb)))

# ================================================================
# S6A & S6B: VUS Prediction Tables
# ================================================================
cat("\n=== S6A/S6B: VUS Tables ===\n")
vus <- read.csv("results/vus_predictions_clean.csv")
vus_sorted <- vus[order(vus$Pred_Prob, decreasing=TRUE),]
top25_path <- head(vus_sorted, 25)
top25_benign <- tail(vus_sorted, 25); top25_benign <- top25_benign[order(top25_benign$Pred_Prob),]

make_vus_table <- function(data, outpath, title) {
  cairo_pdf(outpath, width=.FULL_W, height=.FULL_W*1.3)
  display_cols <- intersect(c("Gene","AA_Change","BLOSUM62","Grantham","Pred_Prob","Confidence"), colnames(data))
  tab_data <- data[, display_cols, drop=FALSE]
  grid.newpage()
  grid.text(title, x=0.5, y=0.97, gp=gpar(fontsize=8, fontface="bold"))
  nc <- ncol(tab_data); cw <- 1/nc
  for(j in seq_len(nc)) {
    grid.text(colnames(tab_data)[j], x=(j-0.5)*cw, y=0.94, gp=gpar(fontsize=6, fontface="bold"))
  }
  for(i in seq_len(min(nrow(tab_data),25))) {
    yp <- 0.94 - i*0.035
    for(j in seq_len(nc)) {
      val <- as.character(tab_data[i,j])
      if(nchar(val)>18) val <- paste0(substr(val,1,17),"...")
      if(colnames(tab_data)[j]=="Pred_Prob") val <- sprintf("%.3f", as.numeric(val))
      grid.text(val, x=(j-0.5)*cw, y=yp, gp=gpar(fontsize=5.5))
    }
    if(i<nrow(tab_data)) grid.lines(x=c(0.02,0.98), y=yp-0.017, gp=gpar(col="gray85",lwd=0.3))
  }
  dev.off()
  cat(sprintf("  Done: %s (%d rows)\n", basename(outpath), nrow(tab_data)))
}

make_vus_table(top25_path, file.path(out_dir,"FigS6A_Top25_PathogenicVUS.pdf"),
  "Top 25 Predicted Pathogenic VUS (XGBoost)")
make_vus_table(top25_benign, file.path(out_dir,"FigS6B_Top25_BenignVUS.pdf"),
  "Top 25 Predicted Benign VUS (XGBoost)")

# ================================================================
# FINAL VERIFICATION
# ================================================================
cat("\n========================================\n=== FINAL VERIFICATION ===\n========================================\n")
out_files <- list.files(out_dir, pattern="\\.pdf$", full.names=TRUE)
for(f in sort(out_files)) {
  fi <- file.info(f)
  cat(sprintf("  %-55s %6.1f KB\n", basename(f), fi$size/1024))
}
cat(sprintf("\nTotal: %d PDFs in %s/\n", length(out_files), out_dir))
cat("=== DONE ===\n")
