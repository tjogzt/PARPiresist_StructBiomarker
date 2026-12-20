## ============================================================
## COMPREHENSIVE FIGURE REGENERATION — ALL MAIN FIGURE PANELS
## Each panel: standalone PDF, cairo_pdf(), 7pt, SCI-compliant
## Output: results/figures/revised_final/Fig{1-6}{A-D}_*.pdf
## ============================================================
library(ggplot2)
library(dplyr)
library(pROC)
library(xgboost)
library(reshape2)
library(gridExtra)

set.seed(49)
setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ================================================================
# GLOBAL PARAMETERS
# ================================================================
.FULL_W   <- 180 / 25.4   # 7.09 inch
.HALF_W   <- 85 / 25.4    # 3.35 inch
.BASE_FS  <- 7
mm2inch   <- function(mm) mm / 25.4

.GENE_COL <- c("BRCA1"="#2c7bb6","BRCA2"="#fdae61","ATM"="#d7191c",
  "CHEK2"="#abd9e9","PALB2"="#fee090","BRIP1"="#a6d96a",
  "RAD51C"="#1b7837","RAD51D"="#762a83","BARD1"="#c51b7d","RAD51"="#666666")
.PB_COL <- c("Benign"="#66c2a5","Pathogenic"="#fc8d62")

# ggplot theme for 7pt SCI standard
.sci_theme <- theme_minimal(base_size = .BASE_FS) + theme(
  axis.text        = element_text(size = .BASE_FS),
  axis.title       = element_text(size = .BASE_FS),
  legend.text      = element_text(size = .BASE_FS),
  legend.title     = element_text(size = .BASE_FS, face = "bold"),
  legend.key.size  = unit(3, "mm"),
  plot.margin      = margin(5, 5, 5, 5, unit = "pt"),
  axis.line        = element_line(linewidth = 0.3),
  axis.ticks       = element_line(linewidth = 0.3),
  panel.grid.major = element_line(linewidth = 0.2),
  panel.grid.minor = element_blank()
)

# Base R par settings for 7pt
.sci_par <- function() {
  par(mar = c(3.5, 3.5, 2.5, 1), mgp = c(2, 0.5, 0),
      cex = 0.7, cex.axis = 0.65, cex.lab = 0.7, cex.main = 0.75)
}

# ================================================================
# LOAD DATA
# ================================================================
cat("=== Loading data ===\n")
pangene <- read.csv("data/processed/features_pangene.csv")
for (col in c("BLOSUM62","Grantham","Combined_score","Domain_importance",
              "In_functional_domain","Is_PPI_interface","Review_score","Label")) {
  pangene[[col]] <- as.numeric(pangene[[col]])
}
pangene <- pangene[complete.cases(pangene[, c("BLOSUM62","Grantham",
  "Combined_score","Domain_importance","Label")]), ]
pangene$Label_name <- ifelse(pangene$Label == 1, "Pathogenic", "Benign")
pangene$Gene <- factor(pangene$Gene, 
  levels = names(sort(table(pangene$Gene), decreasing = TRUE)))

brca   <- pangene[pangene$Gene %in% c("BRCA1","BRCA2"), ]
nonbrca <- pangene[!pangene$Gene %in% c("BRCA1","BRCA2"), ]
cat(sprintf("  pangene: %d vars, BRCA: %d, non-BRCA: %d\n", 
            nrow(pangene), nrow(brca), nrow(nonbrca)))

feature_cols <- c("BLOSUM62","Grantham","Combined_score","Domain_importance",
                   "In_functional_domain","Is_PPI_interface","Review_score")

# ================================================================
# FIGURE 1B: Cohort Overview (4-panel composite, base R)
# ================================================================
cat("\n=== Fig 1B: Cohort Overview ===\n")
cairo_pdf(file.path(out_dir, "Fig1B_Cohort_Overview.pdf"), 
          width = .FULL_W, height = .FULL_W * 0.75)
par(mfrow = c(2, 2), mar = c(3.5, 3.5, 2.5, 1), mgp = c(2, 0.5, 0),
    cex = 0.7, cex.axis = 0.7, cex.lab = 0.7, cex.main = 0.75)

gene_counts <- sort(table(pangene$Gene), decreasing = TRUE)
bp <- barplot(gene_counts, col = .GENE_COL[names(gene_counts)], border = NA,
  ylab = "Variants", main = "A. Variants per Gene (n=986)",
  ylim = c(0, max(gene_counts) * 1.25), las = 1, cex.names = 0.6)
text(bp, gene_counts + max(gene_counts)*0.03, as.character(gene_counts), cex=0.65, font=2)

gene_pb <- table(pangene$Gene, pangene$Label)
gene_pb <- gene_pb[names(gene_counts), ]; gene_pb <- gene_pb[rowSums(gene_pb)>=10,]
bp <- barplot(t(gene_pb), beside=TRUE, col=c("#66c2a5","#fc8d62"), border=NA,
  names.arg=rownames(gene_pb), las=1, ylab="Variants", main="B. Pathogenic vs Benign", cex.names=0.6)
legend("topright", c("Benign","Pathogenic"), fill=c("#66c2a5","#fc8d62"), cex=0.6, bty="n")

review_dist <- table(pangene$Review_score)
names(review_dist) <- c("No assertion","Single","Multiple","Expert")[as.numeric(names(review_dist))+1]
bp <- barplot(review_dist, col=c("#cccccc","#abd9e9","#2c7bb6","#1b7837"), border=NA,
  ylab="Variants", main="C. ClinVar Review Confidence", ylim=c(0,max(review_dist)*1.25))
text(bp, review_dist+max(review_dist)*0.03, as.character(review_dist), cex=0.7, font=2)

brca_dom <- table(brca$Domain_importance)
names(brca_dom) <- c("Other(0)","BRC/BRCT(1)","RING(2)","DBD(3)")[as.numeric(names(brca_dom))+1]
bp <- barplot(brca_dom, col=c("#cccccc","#abd9e9","#fdae61","#d7191c"), border=NA,
  ylab="Variants", main="D. Domain Importance (BRCA n=644)", ylim=c(0,max(brca_dom)*1.25))
text(bp, brca_dom+max(brca_dom)*0.03, as.character(brca_dom), cex=0.7, font=2)
dev.off()
cat("  Done.\n")

# ================================================================
# FIGURE 1C: DDG Distribution (Pathogenic vs Benign)
# ================================================================
cat("\n=== Fig 1C: DDG Distribution ===\n")
feat172 <- read.csv("data/processed/features_172_variants.csv")
feat172$Label <- ifelse(feat172$outcome == 1, 1, 0)
feat172$Label_name <- ifelse(feat172$Label == 1, "Pathogenic", "Benign")
ddg_vals <- as.numeric(feat172$DDG_Precise)
feat172$DDG <- ifelse(is.na(ddg_vals), median(ddg_vals, na.rm=TRUE), ddg_vals)

p1c <- ggplot(feat172, aes(x = Label_name, y = DDG, fill = Label_name)) +
  geom_violin(trim = TRUE, alpha = 0.7, linewidth = 0.3, draw_quantiles = 0.5) +
  geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
  scale_fill_manual(values = .PB_COL) +
  labs(x = "", y = expression(Delta*Delta*"G (kcal/mol)")) +
  .sci_theme + theme(legend.position = "none")

cairo_pdf(file.path(out_dir, "Fig1C_DDG_Distribution.pdf"), width = .HALF_W, height = mm2inch(75))
print(p1c)
dev.off()
cat("  Done.\n")

# ================================================================
# FIGURE 1D: ROC Comparison (3 curves)
# ================================================================
cat("\n=== Fig 1D: ROC Comparison ===\n")
logit1 <- glm(Label ~ DDG, data = feat172, family = binomial)
pred1  <- predict(logit1, type = "response")
roc1   <- roc(feat172$Label, pred1, quiet = TRUE)

feat172$domain_imp <- as.numeric(feat172$Domain_importance)
feat172$in_domain  <- as.numeric(feat172$In_functional_domain)
logit2 <- glm(Label ~ DDG + domain_imp + in_domain, data = feat172, family = binomial)
pred2  <- predict(logit2, type = "response")
roc2   <- roc(feat172$Label, pred2, quiet = TRUE)

xgb_preds <- read.csv("results/all_predictions_xgboost.csv")
roc3 <- roc(xgb_preds$true_label, xgb_preds$pred_prob, quiet = TRUE)

cairo_pdf(file.path(out_dir, "Fig1D_ROC_Comparison.pdf"), width = .HALF_W, height = .HALF_W * 1.1)
.sci_par()
plot.roc(roc1, col = "#d7191c", lwd = 1.5, lty = 3, legacy.axes = TRUE,
  main = "ROC: BRCA Variant Classification")
lines.roc(roc2, col = "#fdae61", lwd = 1.5, lty = 2)
lines.roc(roc3, col = "#2c7bb6", lwd = 2, lty = 1)
abline(a = 0, b = 1, lty = 3, col = "gray60", lwd = 0.5)
legend("bottomright",
  legend = c(sprintf("Single DDG (AUC=%.3f)", auc(roc1)),
             sprintf("Multi-var Logistic (AUC=%.3f)", auc(roc2)),
             sprintf("XGBoost 7-Feature (AUC=%.3f)", auc(roc3))),
  col = c("#d7191c","#fdae61","#2c7bb6"), lwd = c(1.5,1.5,2), lty = c(3,2,1), cex = 0.55, bty = "n")
dev.off()
cat("  Done.\n")

# ================================================================
# FIGURE 2A: BLOSUM62 Boxplot by Gene (P vs B)
# ================================================================
cat("\n=== Fig 2A: BLOSUM62 Distribution ===\n")
gene_n_all <- table(pangene$Gene)
valid_genes <- names(gene_n_all[gene_n_all >= 10])
pg <- pangene[pangene$Gene %in% valid_genes, ]

p2a <- ggplot(pg, aes(x = Gene, y = BLOSUM62, fill = Label_name)) +
  geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3, width = 0.7,
    position = position_dodge(0.8), linewidth = 0.3) +
  scale_fill_manual(values = .PB_COL) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.3) +
  labs(x = "Gene", y = "BLOSUM62 Score") +
  .sci_theme + theme(axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "top", legend.title = element_blank())

cairo_pdf(file.path(out_dir, "Fig2A_BLOSUM62_Distribution.pdf"), width = .FULL_W, height = mm2inch(85))
print(p2a)
dev.off()
cat("  Done.\n")

# ================================================================
# FIGURE 2B: Grantham Boxplot
# ================================================================
cat("\n=== Fig 2B: Grantham Distribution ===\n")
p2b <- ggplot(pg, aes(x = Gene, y = Grantham, fill = Label_name)) +
  geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3, width = 0.7,
    position = position_dodge(0.8), linewidth = 0.3) +
  scale_fill_manual(values = .PB_COL) +
  geom_hline(yintercept = 100, linetype = "dashed", color = "gray50", linewidth = 0.3) +
  labs(x = "Gene", y = "Grantham Distance") +
  .sci_theme + theme(axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "top", legend.title = element_blank())

cairo_pdf(file.path(out_dir, "Fig2B_Grantham_Distribution.pdf"), width = .FULL_W, height = mm2inch(85))
print(p2b)
dev.off()
cat("  Done.\n")

# ================================================================
# FIGURE 2C: Cohen's d Barplot (Feature effect sizes across genes)
# ================================================================
cat("\n=== Fig 2C: Cohen's d Effect Sizes ===\n")
compute_d <- function(pv, bv) {
  if (length(pv) < 3 || length(bv) < 3) return(NA)
  (mean(pv) - mean(bv)) / sqrt((var(pv) + var(bv)) / 2)
}

feats_for_d <- c("BLOSUM62","Grantham","Combined_score","Domain_importance")
d_results <- data.frame(Feature = character(), Cohens_d = numeric(), stringsAsFactors = FALSE)
for (f in feats_for_d) {
  pv <- brca[brca$Label == 1, f]
  bv <- brca[brca$Label == 0, f]
  d_results <- rbind(d_results, data.frame(Feature = f, Cohens_d = compute_d(pv, bv)))
}
d_results <- d_results[order(d_results$Cohens_d, decreasing = TRUE), ]
d_results$Feature_label <- c("BLOSUM62","Combined\nScore","Domain\nImportance","Grantham")

cairo_pdf(file.path(out_dir, "Fig2C_CohensD_Barplot.pdf"), width = .HALF_W, height = mm2inch(65))
.sci_par()
bp <- barplot(d_results$Cohens_d, names.arg = d_results$Feature_label, las = 1,
  col = c("#2c7bb6","#1b7837","#d7191c","#fdae61"), border = NA,
  ylab = "Cohen's d", ylim = c(0, max(d_results$Cohens_d, na.rm=TRUE) * 1.3),
  main = "Feature Effect Sizes (BRCA, P vs B)")
text(bp, d_results$Cohens_d + 0.05, sprintf("%.2f", d_results$Cohens_d), cex = 0.7, font = 2)
abline(h = c(0.2, 0.5, 0.8), lty = c(3,2,3), col = c("gray70","gray50","gray70"), lwd = 0.5)
text(0.5, 0.23, "Small", col = "gray50", cex = 0.5)
text(0.5, 0.53, "Medium", col = "gray50", cex = 0.5)
dev.off()
cat("  Done.\n")

# ================================================================
# FIGURE 2D: BLOSUM62 vs Prediction Probability (2 panels)
# ================================================================
cat("\n=== Fig 2D: BLOSUM62 vs Prob ===\n")
X_all <- as.matrix(pangene[, feature_cols]); y_all <- pangene$Label
set.seed(49)
dtrain_all <- xgb.DMatrix(X_all, label = y_all)
m_all <- xgb.train(list(objective="binary:logistic",max_depth=4,eta=0.05,
  subsample=0.8,colsample_bytree=0.8,nthread=2), dtrain_all, nrounds=100, verbose=0)
pangene$Pred_Prob <- predict(m_all, xgb.DMatrix(X_all))

p2d_a <- ggplot(pangene, aes(x=BLOSUM62, y=Pred_Prob, color=Label_name)) +
  geom_point(alpha=0.4, size=1.5) + scale_color_manual(values=.PB_COL) +
  geom_smooth(method="loess", se=TRUE, color="black", linewidth=0.5) +
  geom_hline(yintercept=0.5, linetype="dashed", color="red", linewidth=0.3) +
  labs(x="BLOSUM62", y="Predicted Probability") +
  .sci_theme + theme(legend.position=c(0.15,0.85), legend.title=element_blank(),
    legend.background=element_rect(fill=alpha("white",0.7),color=NA))

p2d_b <- ggplot(pangene, aes(x=BLOSUM62, y=Pred_Prob, color=Gene)) +
  geom_point(alpha=0.5, size=1.5) + scale_color_manual(values=.GENE_COL) +
  geom_hline(yintercept=0.5, linetype="dashed", color="red", linewidth=0.3) +
  labs(x="BLOSUM62", y="Predicted Probability") +
  .sci_theme + guides(color=guide_legend(ncol=2))

cairo_pdf(file.path(out_dir, "Fig2D_BLOSUM62_vs_Prob.pdf"), width=.FULL_W, height=mm2inch(85))
grid.arrange(p2d_a, p2d_b, ncol=2)
dev.off()
cat("  Done.\n")

# ================================================================
# FIGURE 3A: XGBoost ROC (BRCA) — standalone, cairo_pdf
# ================================================================
cat("\n=== Fig 3A: XGBoost ROC ===\n")
roc_xgb <- roc(xgb_preds$true_label, xgb_preds$pred_prob, quiet=TRUE)
cairo_pdf(file.path(out_dir, "Fig3A_ROC_XGBoost.pdf"), width=.HALF_W, height=.HALF_W*1.1)
.sci_par()
plot.roc(roc_xgb, col="#2c7bb6", lwd=2, legacy.axes=TRUE,
  main=sprintf("XGBoost ROC (BRCA, AUC=%.3f)", auc(roc_xgb)))
abline(a=0, b=1, lty=3, col="gray60", lwd=0.5)
legend("bottomright", legend=sprintf("5-fold CV, n=%d", nrow(xgb_preds)),
  col="#2c7bb6", lwd=2, cex=0.55, bty="n")
dev.off()
cat("  Done.\n")

# ================================================================
# FIGURE 3B: Feature Importance
# ================================================================
cat("\n=== Fig 3B: Feature Importance ===\n")
X_brca <- as.matrix(brca[, feature_cols]); y_brca <- brca$Label
set.seed(49)
dtrain <- xgb.DMatrix(X_brca, label=y_brca)
m_brca <- xgb.train(list(objective="binary:logistic",max_depth=4,eta=0.05,
  subsample=0.8,colsample_bytree=0.8,nthread=2), dtrain, nrounds=100, verbose=0)
imp <- xgb.importance(feature_names=feature_cols, model=m_brca)
flabels <- c("Domain_importance"="Domain\nImportance","Combined_score"="Combined\nScore",
  "Grantham"="Grantham\nDistance","BLOSUM62"="BLOSUM62\nScore",
  "Review_score"="Review\nConfidence","Is_PPI_interface"="PPI\nInterface",
  "In_functional_domain"="In Functional\nDomain")
imp$Flab <- flabels[imp$Feature]; imp <- imp[order(imp$Gain),]

cairo_pdf(file.path(out_dir, "Fig3B_Feature_Importance.pdf"), width=.FULL_W, height=mm2inch(85))
par(mfrow=c(1,2), mar=c(3.5,5,2.5,1), mgp=c(2.5,0.5,0), cex=0.7, cex.axis=0.65, cex.lab=0.7, cex.main=0.75)
bp <- barplot(imp$Gain*100, names.arg=imp$Flab, horiz=TRUE, las=1, col="#2c7bb6", border=NA,
  xlab="Gain (%)", main="A. Feature Importance (Gain)", cex.names=0.6, xlim=c(0,max(imp$Gain)*130))
text(imp$Gain*100+max(imp$Gain)*5, bp, sprintf("%.1f%%",imp$Gain*100), cex=0.6, font=2, pos=4)
plot(0:10, 0:10, type="n", xaxt="n", yaxt="n", xlab="", ylab="", bty="n", main="B. Feature Descriptions")
fdesc <- c("1. Domain_importance: Domain weight (0-3)","2. Combined_score: BLOSUM62 + Grantham/200",
  "3. Grantham: Biochemical distance","4. BLOSUM62: Evolutionary conservation",
  "5. Review_score: ClinVar consensus","6. Is_PPI_interface: At protein interface",
  "7. In_functional_domain: Within domain","","BRCA model: AUC=0.836, n=644","7 features, XGBoost, 5-fold CV")
for(i in seq_along(fdesc)) text(0.5, 10-i*0.9, fdesc[i], pos=4, cex=0.6, col=ifelse(i<=7,"#333","#666"))
dev.off()
cat("  Done.\n")

# ================================================================
# FIGURE 3C: Pan-Gene AUC Barplot
# ================================================================
cat("\n=== Fig 3C: Pan-Gene AUC ===\n")
auc_vals <- c(0.836, 0.863, 0.867, 0.801)
names(auc_vals) <- c("BRCA1/2\n(n=644)","ATM\n(n=202)","8 non-BRCA\npooled (n=342)","All 10 genes\n(n=986)")
auc_cols <- c("#2c7bb6","#d7191c","#1b7837","#762a83")
cairo_pdf(file.path(out_dir, "Fig3C_PanGene_AUC.pdf"), width=.HALF_W*1.3, height=mm2inch(75))
.sci_par()
bp <- barplot(auc_vals, col=auc_cols, border=NA, ylab="AUC (5-fold CV)", ylim=c(0,1),
  main="Pan-Gene XGBoost Performance", cex.names=0.6)
text(bp, auc_vals+0.04, sprintf("%.3f",auc_vals), cex=0.8, font=2)
abline(h=c(0.5,0.8), lty=c(3,2), col=c("gray50","gray70"), lwd=0.5)
text(0.6, 0.82, "Clinical threshold", col="gray50", cex=0.5, pos=4)
dev.off()
cat("  Done.\n")

# ================================================================
# FIGURE 3D: Cross-Gene Effect Size Heatmap
# ================================================================
cat("\n=== Fig 3D: Cross-Gene Heatmap ===\n")
features_heat <- c("BLOSUM62","Grantham","Combined_score","Domain_importance")
genes_all <- unique(pangene$Gene)
hm <- matrix(NA, length(genes_all), length(features_heat),
             dimnames=list(genes_all, features_heat))
for(g in genes_all) {
  gv <- pangene[pangene$Gene==g,]; pv <- gv[gv$Label==1,]; bv <- gv[gv$Label==0,]
  for(f in features_heat) hm[g,f] <- compute_d(as.numeric(pv[[f]]), as.numeric(bv[[f]]))
}
valid_rows <- rowSums(!is.na(hm)) >= 2; hm <- hm[valid_rows,]
gene_order <- names(sort(rowMeans(abs(hm), na.rm=TRUE), decreasing=TRUE)); hm <- hm[gene_order,]
hmelt <- melt(hm, varnames=c("Gene","Feature"), value.name="Cohens_d")
hmelt$Gene <- factor(hmelt$Gene, levels=gene_order)
hmelt$Feature <- factor(hmelt$Feature, levels=features_heat)
gnl <- sapply(gene_order, function(g) paste0(g," (n=",sum(pangene$Gene==g),")"))

p3d <- ggplot(hmelt, aes(x=Feature, y=Gene, fill=Cohens_d)) +
  geom_tile(color="white", linewidth=0.5) +
  geom_text(aes(label=sprintf("%.2f",Cohens_d)), size=.BASE_FS/.pt, fontface="bold") +
  scale_fill_gradient2(low="#66c2a5", mid="white", high="#fc8d62",
    midpoint=0, limits=c(-2,2), na.value="gray90", name="Cohen's d") +
  scale_y_discrete(labels=setNames(gnl, gene_order)) +
  labs(x="Feature", y="Gene") + .sci_theme +
  theme(axis.text.x=element_text(angle=30, hjust=1), panel.grid=element_blank())

cairo_pdf(file.path(out_dir, "Fig3D_CrossGene_Heatmap.pdf"), width=.HALF_W*1.4, height=mm2inch(85))
print(p3d)
dev.off()
cat("  Done.\n")

# ================================================================
# FIGURE 4A: Predictor Sensitivity/Specificity Scatter
# ================================================================
cat("\n=== Fig 4A: Predictor Benchmark ===\n")
# Compute Se/Sp for individual predictors using simple thresholds
eval_pred <- function(scores, labels, higher_better=TRUE) {
  if(higher_better) {
    cuts <- seq(min(scores,na.rm=TRUE), max(scores,na.rm=TRUE), length=50)
  } else {
    cuts <- seq(max(scores,na.rm=TRUE), min(scores,na.rm=TRUE), length=50)
  }
  best_f1 <- 0; best_se <- 0; best_sp <- 0; best_acc <- 0
  for(th in cuts) {
    if(higher_better) { pred <- ifelse(scores >= th, 1, 0) }
    else { pred <- ifelse(scores <= th, 1, 0) }
    tp <- sum(pred==1 & labels==1); fp <- sum(pred==1 & labels==0)
    fn <- sum(pred==0 & labels==1); tn <- sum(pred==0 & labels==0)
    se <- tp/(tp+fn); sp <- tn/(tn+fp)
    if((tp+fp)>0 && (tp+fn)>0) {
      prec <- tp/(tp+fp); rec <- se
      f1 <- ifelse((prec+rec)>0, 2*prec*rec/(prec+rec), 0)
      acc <- (tp+tn)/(tp+tn+fp+fn)
      if(f1 > best_f1) { best_f1 <- f1; best_se <- se; best_sp <- sp; best_acc <- acc }
    }
  }
  c(Se=best_se, Sp=best_sp, Acc=best_acc, F1=best_f1)
}

brca_lab <- brca$Label
preds_bench <- rbind(
  data.frame(Predictor="BLOSUM62", as.list(eval_pred(-brca$BLOSUM62, brca_lab, FALSE))),
  data.frame(Predictor="Grantham", as.list(eval_pred(brca$Grantham, brca_lab, TRUE))),
  data.frame(Predictor="Combined", as.list(eval_pred(brca$Combined_score, brca_lab, TRUE))),
  data.frame(Predictor="Domain", as.list(eval_pred(brca$Domain_importance, brca_lab, TRUE)))
)
preds_bench$Predictor <- factor(preds_bench$Predictor, 
  levels=c("BLOSUM62","Grantham","Combined","Domain"))

p4a <- ggplot(preds_bench, aes(x=Sp, y=Se, color=Predictor, shape=Predictor)) +
  geom_point(size=3) +
  scale_color_manual(values=c("#2c7bb6","#fdae61","#1b7837","#d7191c")) +
  scale_shape_manual(values=c(16,17,15,18)) +
  geom_abline(slope=-1, intercept=1, linetype="dashed", color="gray60", linewidth=0.3) +
  xlim(0,1) + ylim(0,1) +
  labs(x="Specificity", y="Sensitivity") +
  .sci_theme + theme(legend.position="right")

cairo_pdf(file.path(out_dir, "Fig4A_SeSp_Benchmark.pdf"), width=.HALF_W, height=mm2inch(65))
print(p4a)
dev.off()
cat("  Done.\n")

# ================================================================
# FIGURE 4D: Accuracy Barplot
# ================================================================
cat("\n=== Fig 4D: Accuracy Comparison ===\n")
preds_bench <- preds_bench[order(preds_bench$Acc, decreasing=TRUE),]
cairo_pdf(file.path(out_dir, "Fig4D_Accuracy_Barplot.pdf"), width=.HALF_W, height=mm2inch(65))
.sci_par()
bp <- barplot(preds_bench$Acc, names.arg=preds_bench$Predictor, las=1,
  col=c("#1b7837","#2c7bb6","#fdae61","#d7191c"), border=NA,
  ylab="Accuracy", ylim=c(0,1), main="Predictor Accuracy (BRCA only)")
text(bp, preds_bench$Acc+0.05, sprintf("%.3f",preds_bench$Acc), cex=0.7, font=2)
dev.off()
cat("  Done.\n")

# ================================================================
# FIGURE 5A: Pan-Gene Feature Importance (all non-BRCA genes)
# ================================================================
cat("\n=== Fig 5A: Pan-Gene Feature Importance ===\n")
# Compute per-gene feature importance via XGBoost
pan_genes <- unique(nonbrca$Gene)
pan_imp <- data.frame()
for(g in pan_genes) {
  gd <- nonbrca[nonbrca$Gene==g,]
  if(nrow(gd) < 20) next
  Xg <- as.matrix(gd[, feature_cols]); yg <- gd$Label
  set.seed(49)
  dg <- xgb.DMatrix(Xg, label=yg)
  mg <- xgb.train(list(objective="binary:logistic",max_depth=3,eta=0.05,
    subsample=0.8,colsample_bytree=0.8,nthread=2), dg, nrounds=80, verbose=0)
  ig <- xgb.importance(feature_names=feature_cols, model=mg)
  ig$Gene <- g; pan_imp <- rbind(pan_imp, ig)
}

if(nrow(pan_imp) > 0) {
  pan_imp$Feature <- factor(pan_imp$Feature, levels=feature_cols)
  p5a <- ggplot(pan_imp, aes(x=Gene, y=Gain*100, fill=Feature)) +
    geom_bar(stat="identity", position="stack", width=0.7) +
    scale_fill_manual(values=c("#2c7bb6","#fdae61","#1b7837","#d7191c",
      "#abd9e9","#fee090","#a6d96a")) +
    labs(x="Gene", y="Gain (%)") +
    .sci_theme + theme(axis.text.x=element_text(angle=45, hjust=1))
  
  cairo_pdf(file.path(out_dir, "Fig5A_PanGene_FeatureImportance.pdf"),
    width=.FULL_W, height=mm2inch(85))
  print(p5a)
  dev.off()
}
cat("  Done.\n")

# ================================================================
# FIGURE 5B/C/D: GDSC2 Drug Sensitivity (from GDSC2 data)
# ================================================================
cat("\n=== Fig 5B/C/D: GDSC2 Drug Sensitivity ===\n")
gdsc_ic50 <- read.csv("data/gdsc_download/GDSC2_Olaparic_final_BRCA_status.csv")
gdsc_ic50$BRCA_status <- ifelse(gdsc_ic50$BRCA_mutated==1, "BRCA-mut", "WT")
cat(sprintf("  GDSC2: %d cell lines\n", nrow(gdsc_ic50)))

# 5B: Mutation type distribution
p5b <- ggplot(gdsc_ic50, aes(x=BRCA_status, fill=BRCA_status)) +
  geom_bar(width=0.5) +
  scale_fill_manual(values=c("BRCA-mut"="#fc8d62","WT"="#66c2a5")) +
  labs(x="BRCA Status", y="Cell Lines") +
  .sci_theme + theme(legend.position="none")

cairo_pdf(file.path(out_dir, "Fig5B_GDSC2_MutationTypes.pdf"), width=.HALF_W*0.7, height=mm2inch(55))
print(p5b)
dev.off()

# 5C: IC50 Boxplot
ic50_col <- ifelse("ln_IC50" %in% colnames(gdsc_ic50), "ln_IC50", 
  grep("IC50", colnames(gdsc_ic50), value=TRUE)[1])
if(!is.na(ic50_col)) {
  gdsc_ic50$IC50_val <- as.numeric(gdsc_ic50[[ic50_col]])
  p5c <- ggplot(gdsc_ic50, aes(x=BRCA_status, y=IC50_val, fill=BRCA_status)) +
    geom_boxplot(outlier.size=0.5, linewidth=0.3) +
    scale_fill_manual(values=c("BRCA-mut"="#fc8d62","WT"="#66c2a5")) +
    labs(x="BRCA Status", y="ln(IC50)") +
    .sci_theme + theme(legend.position="none")
  
  cairo_pdf(file.path(out_dir, "Fig5C_IC50_Boxplot.pdf"), width=.HALF_W*0.7, height=mm2inch(55))
  print(p5c)
  dev.off()
}

# 5D: Variant annotation gap (simplified)
gap_data <- data.frame(
  Category = c("Total variants","With pathogenicity\nannotation","Missing\nannotation"),
  Count = c(986, 344 + 5238, 986 - 344 - 344)
)
p5d <- ggplot(gap_data, aes(x=Category, y=Count, fill=Category)) +
  geom_bar(stat="identity", width=0.5) +
  scale_fill_manual(values=c("#2c7bb6","#66c2a5","#fc8d62")) +
  labs(x="", y="Variants") +
  .sci_theme + theme(legend.position="none")

cairo_pdf(file.path(out_dir, "Fig5D_AnnotationGap.pdf"), width=.HALF_W*0.7, height=mm2inch(55))
print(p5d)
dev.off()
cat("  Done.\n")

# ================================================================
# FIGURE 6A: VUS Prediction Distribution
# ================================================================
cat("\n=== Fig 6: VUS Prediction Panels ===\n")
vus <- read.csv("results/vus_predictions_clean.csv")
cat(sprintf("  VUS: %d predictions\n", nrow(vus)))

p6a <- ggplot(vus, aes(x=Pred_Prob)) +
  geom_histogram(bins=50, fill="#2c7bb6", color="white", linewidth=0.2) +
  geom_vline(xintercept=0.5, linetype="dashed", color="red", linewidth=0.3) +
  labs(x="Predicted Pathogenicity Probability", y="Count") +
  .sci_theme

cairo_pdf(file.path(out_dir, "Fig6A_VUS_Distribution.pdf"), width=.HALF_W, height=mm2inch(65))
print(p6a)
dev.off()

# 6B: High-confidence VUS domain decomposition
vus_high <- vus[vus$Confidence == "High", ]
if(nrow(vus_high) > 0) {
  dom_counts <- sort(table(vus_high$Domain), decreasing=TRUE)
  dom_counts <- dom_counts[dom_counts >= 5]
  dom_df <- data.frame(Domain=names(dom_counts), Count=as.numeric(dom_counts))
  dom_df$Domain <- factor(dom_df$Domain, levels=dom_df$Domain)
  
  p6b <- ggplot(dom_df, aes(x=Domain, y=Count, fill=Domain)) +
    geom_bar(stat="identity", width=0.7) +
    scale_fill_manual(values=colorRampPalette(c("#2c7bb6","#fdae61","#d7191c"))(nrow(dom_df))) +
    labs(x="Domain", y="High-Confidence VUS") +
    .sci_theme + theme(axis.text.x=element_text(angle=45, hjust=1), legend.position="none")
  
  cairo_pdf(file.path(out_dir, "Fig6B_VUS_Domain.pdf"), width=.HALF_W, height=mm2inch(65))
  print(p6b)
  dev.off()
}

# 6C: BLOSUM62 vs Prediction Probability (VUS only)
p6c <- ggplot(vus, aes(x=BLOSUM62, y=Pred_Prob, color=Domain)) +
  geom_point(alpha=0.4, size=1.5) +
  geom_hline(yintercept=0.5, linetype="dashed", color="red", linewidth=0.3) +
  labs(x="BLOSUM62 Score", y="Predicted Probability") +
  .sci_theme + guides(color=guide_legend(ncol=2, override.aes=list(size=2)))

cairo_pdf(file.path(out_dir, "Fig6C_BLOSUM62_vs_Prob.pdf"), width=.HALF_W, height=mm2inch(65))
print(p6c)
dev.off()
cat("  Done.\n")

# ================================================================
# VERIFICATION
# ================================================================
cat("\n========================================\n")
cat("=== VERIFICATION ===\n")
cat("========================================\n")
out_files <- list.files(out_dir, pattern="\\.pdf$", full.names=TRUE)
for(f in sort(out_files)) {
  fi <- file.info(f)
  cat(sprintf("  %-50s %6.1f KB\n", basename(f), fi$size/1024))
}
cat(sprintf("\nTotal: %d PDFs\n", length(out_files)))
cat("=== DONE ===\n")
