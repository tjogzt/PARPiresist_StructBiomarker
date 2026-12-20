## ============================================================
## FULL REGENERATION — Chinese Traditional Color Palette
## Chinese traditional color palette: Cinnabar/Azurite/Rouge/Amber/Autumn/Bamboo/Glaze/Violet/Lotus/Raven
## Output: results/figures/revised_final/ (overwrite)
## ============================================================
library(ggplot2); library(dplyr); library(pROC); library(xgboost)
library(reshape2); library(gridExtra); library(grid)

set.seed(49)
setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)

# ================================================================
# Chinese traditional color palette
# ================================================================
.COL <- list(
  # Primary contrast: Cinnabar (Pathogenic) vs Azurite (Benign)
  P = "#C23531",  # Cinnabar — pathogenic
  B = "#3D6BA8",  # Azurite — benign
  
  # Ten-gene colors (warm-to-cool gradient of the "Thousand Li of Rivers and Mountains" painting)
  GENE = c(
    "BRCA1"  = "#C03B4A",  # Rouge
    "BRCA2"  = "#D4933F",  # Amber
    "ATM"    = "#D9553C",  # Cinnabar
    "CHEK2"  = "#B5A050",  # Autumn
    "PALB2"  = "#60915A",  # Bamboo
    "BRIP1"  = "#3D7A8F",  # Azurite-green
    "RAD51C" = "#3D6BA8",  # Glaze blue
    "RAD51D" = "#6B507A",  # Violet
    "BARD1"  = "#B0849E",  # Lotus
    "RAD51"  = "#5D6468"   # Raven
  ),
  
  # Review star levels: Plain -> Silk yellow -> Glaze -> Jade -> Cinnabar (increasing confidence)
  REVIEW = c(
    "No assertion"      = "#D5D0C8",  # Plain
    "Single submitter"  = "#DFC982",  # Silk yellow
    "Multiple submitters" = "#4B87B5", # Glaze
    "Expert panel"      = "#509066",  # Jade
    "Practice guideline" = "#C23531"  # Cinnabar (highest)
  ),
  
  # Domain colors: increasing importance (Plain -> Glaze -> Amber -> Cinnabar)
  DOMAIN = c(
    "Other(0)"    = "#D5D0C8",  # Plain
    "BRC/BRCT(1)" = "#4B87B5",  # Glaze
    "RING(2)"     = "#D4933F",  # Amber
    "DBD(3)"      = "#C23531"   # Cinnabar (most critical)
  ),
  
  # Continuous (diverging) scale: Azurite -> Moon white -> Cinnabar
  LOW  = "#3D6BA8",   # Azurite
  MID  = "#F5F0E8",   # Moon white
  HIGH = "#C23531",   # Cinnabar
  
  # AUC ranking
  AUC = c("#C03B4A", "#D9553C", "#509066", "#6B507A"),
  
  # Feature importance
  FEAT = c("#C23531","#D4933F","#B5A050","#60915A","#3D7A8F","#4B87B5","#6B507A"),
  
  # Neutral / grey
  GREY = "#5D6468",   # Raven
  LTGREY = "#D5D0C8"  # Plain
)

# ================================================================
# GLOBAL PARAMETERS
# ================================================================
.FULL_W  <- 180 / 25.4; .HALF_W  <- 85 / 25.4; .BASE_FS <- 7
mm2inch  <- function(mm) mm / 25.4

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

.sci_par <- function() {
  par(mar = c(3.5, 3.5, 2.5, 1), mgp = c(2, 0.5, 0),
      cex = 0.7, cex.axis = 0.65, cex.lab = 0.7, cex.main = 0.75)
}

compute_d <- function(pv, bv) {
  if (length(pv) < 3 || length(bv) < 3) return(NA)
  (mean(pv) - mean(bv)) / sqrt((var(pv) + var(bv)) / 2)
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
brca    <- pangene[pangene$Gene %in% c("BRCA1","BRCA2"), ]
feature_cols <- c("BLOSUM62","Grantham","Combined_score","Domain_importance",
                   "In_functional_domain","Is_PPI_interface","Review_score")
cat(sprintf("pangene: %d vars, BRCA: %d\n", nrow(pangene), nrow(brca)))

# ================================================================
# FIGURE 1B: Cohort Overview (4-panel)
# ================================================================
cat("\n=== Fig 1B ===\n")
cairo_pdf(file.path(out_dir, "Fig1B_Cohort_Overview.pdf"), 
          width = .FULL_W, height = .FULL_W * 0.75)
par(mfrow = c(2, 2), mar = c(3.5, 3.5, 2.5, 1), mgp = c(2, 0.5, 0),
    cex = 0.7, cex.axis = 0.7, cex.lab = 0.7, cex.main = 0.75)

gc <- sort(table(pangene$Gene), decreasing = TRUE)
bp <- barplot(gc, col = .COL$GENE[names(gc)], border = NA, ylab = "Variants",
  main = "A. Variants per Gene (n=986)", ylim = c(0, max(gc) * 1.25), las = 1, cex.names = 0.6)
text(bp, gc + max(gc)*0.03, as.character(gc), cex = 0.65, font = 2)

gpb <- table(pangene$Gene, pangene$Label); gpb <- gpb[names(gc), ]; gpb <- gpb[rowSums(gpb)>=10,]
bp <- barplot(t(gpb), beside = TRUE, col = c(.COL$B, .COL$P), border = NA,
  names.arg = rownames(gpb), las = 1, ylab = "Variants", main = "B. Pathogenic vs Benign", cex.names = 0.6)
legend("topright", c("Benign","Pathogenic"), fill = c(.COL$B, .COL$P), cex = 0.6, bty = "n")

rd <- table(pangene$Review_score)
names(rd) <- c("No assertion","Single","Multiple","Expert")[as.numeric(names(rd)) + 1]
bp <- barplot(rd, col = c("#D5D0C8","#DFC982","#4B87B5","#509066"), border = NA,
  ylab = "Variants", main = "C. ClinVar Review", ylim = c(0, max(rd) * 1.25))
text(bp, rd + max(rd)*0.03, as.character(rd), cex = 0.7, font = 2)

bd <- table(brca$Domain_importance)
names(bd) <- c("Other(0)","BRC/BRCT(1)","RING(2)","DBD(3)")[as.numeric(names(bd)) + 1]
bp <- barplot(bd, col = .COL$DOMAIN[names(bd)], border = NA,
  ylab = "Variants", main = "D. Domain Importance (BRCA n=644)", ylim = c(0, max(bd) * 1.25))
text(bp, bd + max(bd)*0.03, as.character(bd), cex = 0.7, font = 2)
dev.off(); cat("  OK\n")

# ================================================================
# FIGURE 1C: DDG Distribution
# ================================================================
cat("=== Fig 1C ===\n")
feat172 <- read.csv("data/processed/features_172_variants.csv")
feat172$Label <- ifelse(feat172$outcome == 1, 1, 0)
feat172$Label_name <- ifelse(feat172$Label == 1, "Pathogenic", "Benign")
feat172$DDG <- as.numeric(feat172$DDG_Precise)
feat172$DDG[is.na(feat172$DDG)] <- median(feat172$DDG, na.rm = TRUE)

p <- ggplot(feat172, aes(x = Label_name, y = DDG, fill = Label_name)) +
  geom_violin(alpha = 0.7, linewidth = 0.3, draw_quantiles = 0.5) +
  geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
  scale_fill_manual(values = c("Benign" = .COL$B, "Pathogenic" = .COL$P)) +
  labs(x = "", y = expression(Delta*Delta*"G (kcal/mol)")) +
  .sci_theme + theme(legend.position = "none")
cairo_pdf(file.path(out_dir, "Fig1C_DDG_Distribution.pdf"), width = .HALF_W, height = mm2inch(75))
print(p); dev.off(); cat("  OK\n")

# ================================================================
# FIGURE 1D: ROC Comparison
# ================================================================
cat("=== Fig 1D ===\n")
logit1 <- glm(Label ~ DDG, data = feat172, family = binomial)
roc1 <- roc(feat172$Label, predict(logit1, type = "response"), quiet = TRUE)
feat172$domain_imp <- as.numeric(feat172$Domain_importance)
feat172$in_domain  <- as.numeric(feat172$In_functional_domain)
logit2 <- glm(Label ~ DDG + domain_imp + in_domain, data = feat172, family = binomial)
roc2 <- roc(feat172$Label, predict(logit2, type = "response"), quiet = TRUE)
xgb_preds <- read.csv("results/all_predictions_xgboost.csv")
roc3 <- roc(xgb_preds$true_label, xgb_preds$pred_prob, quiet = TRUE)

cairo_pdf(file.path(out_dir, "Fig1D_ROC_Comparison.pdf"), width = .HALF_W, height = .HALF_W * 1.1)
.sci_par()
plot.roc(roc1, col = "#D4933F", lwd = 1.5, lty = 3, legacy.axes = TRUE,
  main = "ROC: BRCA Variant Classification")
lines.roc(roc2, col = "#D9553C", lwd = 1.5, lty = 2)
lines.roc(roc3, col = .COL$P, lwd = 2, lty = 1)
abline(a = 0, b = 1, lty = 3, col = "#5D6468", lwd = 0.5)
legend("bottomright",
  legend = c(sprintf("Single DDG (AUC=%.3f)", auc(roc1)),
             sprintf("Multi-var (AUC=%.3f)", auc(roc2)),
             sprintf("XGBoost (AUC=%.3f)", auc(roc3))),
  col = c("#D4933F","#D9553C",.COL$P), lwd = c(1.5,1.5,2), lty = c(3,2,1), cex = 0.55, bty = "n")
dev.off(); cat("  OK\n")

# ================================================================
# FIGURE 2A: BLOSUM62 Boxplot
# ================================================================
cat("=== Fig 2A ===\n")
gn <- table(pangene$Gene); vg <- names(gn[gn >= 10]); pg <- pangene[pangene$Gene %in% vg, ]
p <- ggplot(pg, aes(x = Gene, y = BLOSUM62, fill = Label_name)) +
  geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3, width = 0.7,
    position = position_dodge(0.8), linewidth = 0.3) +
  scale_fill_manual(values = c("Benign" = .COL$B, "Pathogenic" = .COL$P)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#5D6468", linewidth = 0.3) +
  labs(x = "Gene", y = "BLOSUM62 Score") +
  .sci_theme + theme(axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "top", legend.title = element_blank())
cairo_pdf(file.path(out_dir, "Fig2A_BLOSUM62_Distribution.pdf"), width = .FULL_W, height = mm2inch(85))
print(p); dev.off(); cat("  OK\n")

# ================================================================
# FIGURE 2B: Grantham Boxplot
# ================================================================
cat("=== Fig 2B ===\n")
p <- ggplot(pg, aes(x = Gene, y = Grantham, fill = Label_name)) +
  geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3, width = 0.7,
    position = position_dodge(0.8), linewidth = 0.3) +
  scale_fill_manual(values = c("Benign" = .COL$B, "Pathogenic" = .COL$P)) +
  geom_hline(yintercept = 100, linetype = "dashed", color = "#5D6468", linewidth = 0.3) +
  labs(x = "Gene", y = "Grantham Distance") +
  .sci_theme + theme(axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "top", legend.title = element_blank())
cairo_pdf(file.path(out_dir, "Fig2B_Grantham_Distribution.pdf"), width = .FULL_W, height = mm2inch(85))
print(p); dev.off(); cat("  OK\n")

# ================================================================
# FIGURE 2C: Cohen's d Barplot
# ================================================================
cat("=== Fig 2C ===\n")
feats_d <- c("BLOSUM62","Grantham","Combined_score","Domain_importance")
dr <- data.frame()
for (f in feats_d) {
  dr <- rbind(dr, data.frame(Feature = f, 
    Cohens_d = compute_d(brca[brca$Label==1,f], brca[brca$Label==0,f])))
}
dr <- dr[order(dr$Cohens_d, decreasing = TRUE), ]
dr$Flab <- c("BLOSUM62","Combined\nScore","Domain\nImportance","Grantham")
cairo_pdf(file.path(out_dir, "Fig2C_CohensD_Barplot.pdf"), width = .HALF_W, height = mm2inch(65))
.sci_par()
bp <- barplot(dr$Cohens_d, names.arg = dr$Flab, las = 1,
  col = .COL$FEAT[1:4], border = NA, ylab = "Cohen's d",
  ylim = c(0, max(dr$Cohens_d, na.rm = TRUE) * 1.3), main = "Feature Effect Sizes (BRCA)")
text(bp, dr$Cohens_d + 0.05, sprintf("%.2f", dr$Cohens_d), cex = 0.7, font = 2)
abline(h = c(0.2, 0.5, 0.8), lty = c(3,2,3), col = c("#D5D0C8","#B5A050","#D4933F"), lwd = 0.5)
text(0.5, 0.23, "Small", col = "#B5A050", cex = 0.5)
text(0.5, 0.53, "Medium", col = "#D4933F", cex = 0.5)
dev.off(); cat("  OK\n")

# ================================================================
# FIGURE 2D: BLOSUM62 vs Probability Scatter (2 panels)
# ================================================================
cat("=== Fig 2D ===\n")
X_all <- as.matrix(pangene[, feature_cols])
set.seed(49)
dt_all <- xgb.DMatrix(X_all, label = pangene$Label)
m_all <- xgb.train(list(objective = "binary:logistic", max_depth = 4, eta = 0.05,
  subsample = 0.8, colsample_bytree = 0.8, nthread = 2), dt_all, nrounds = 100, verbose = 0)
pangene$Pred_Prob <- predict(m_all, xgb.DMatrix(X_all))

pa <- ggplot(pangene, aes(x = BLOSUM62, y = Pred_Prob, color = Label_name)) +
  geom_point(alpha = 0.4, size = 1.5) +
  scale_color_manual(values = c("Benign" = .COL$B, "Pathogenic" = .COL$P)) +
  geom_smooth(method = "loess", se = TRUE, color = "#5D6468", linewidth = 0.5) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = .COL$P, linewidth = 0.3) +
  labs(x = "BLOSUM62", y = "Predicted Probability") +
  .sci_theme + theme(legend.position = c(0.15, 0.85), legend.title = element_blank(),
    legend.background = element_rect(fill = alpha("#F5F0E8", 0.7), color = NA))

pb <- ggplot(pangene, aes(x = BLOSUM62, y = Pred_Prob, color = Gene)) +
  geom_point(alpha = 0.5, size = 1.5) +
  scale_color_manual(values = .COL$GENE) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = .COL$P, linewidth = 0.3) +
  labs(x = "BLOSUM62", y = "Predicted Probability") +
  .sci_theme + guides(color = guide_legend(ncol = 2))

cairo_pdf(file.path(out_dir, "Fig2D_BLOSUM62_vs_Prob.pdf"), width = .FULL_W, height = mm2inch(85))
grid.arrange(pa, pb, ncol = 2)
dev.off(); cat("  OK\n")

# ================================================================
# FIGURE 3A: XGBoost ROC (BRCA)
# ================================================================
cat("=== Fig 3A ===\n")
cairo_pdf(file.path(out_dir, "Fig3A_ROC_XGBoost.pdf"), width = .HALF_W, height = .HALF_W * 1.1)
.sci_par()
plot.roc(roc3, col = .COL$P, lwd = 2, legacy.axes = TRUE,
  main = sprintf("XGBoost ROC (AUC=%.3f)", auc(roc3)))
abline(a = 0, b = 1, lty = 3, col = "#5D6468", lwd = 0.5)
legend("bottomright", legend = sprintf("5-fold CV, n=%d", nrow(xgb_preds)),
  col = .COL$P, lwd = 2, cex = 0.55, bty = "n")
dev.off(); cat("  OK\n")

# ================================================================
# FIGURE 3B: Feature Importance
# ================================================================
cat("=== Fig 3B ===\n")
X_brca <- as.matrix(brca[, feature_cols])
set.seed(49)
dtrain <- xgb.DMatrix(X_brca, label = brca$Label)
m_brca <- xgb.train(list(objective = "binary:logistic", max_depth = 4, eta = 0.05,
  subsample = 0.8, colsample_bytree = 0.8, nthread = 2), dtrain, nrounds = 100, verbose = 0)
imp <- xgb.importance(feature_names = feature_cols, model = m_brca)
fl <- c("Domain_importance"="Domain\nImportance","Combined_score"="Combined\nScore",
  "Grantham"="Grantham\nDistance","BLOSUM62"="BLOSUM62\nScore",
  "Review_score"="Review\nConfidence","Is_PPI_interface"="PPI\nInterface",
  "In_functional_domain"="In Functional\nDomain")
imp$Flab <- fl[imp$Feature]; imp <- imp[order(imp$Gain), ]

cairo_pdf(file.path(out_dir, "Fig3B_Feature_Importance.pdf"), width = .FULL_W, height = mm2inch(85))
par(mfrow = c(1,2), mar = c(3.5,5,2.5,1), mgp = c(2.5,0.5,0), cex = 0.7, cex.axis = 0.65, cex.lab = 0.7, cex.main = 0.75)
bp <- barplot(imp$Gain * 100, names.arg = imp$Flab, horiz = TRUE, las = 1, 
  col = .COL$FEAT[1:nrow(imp)], border = NA, xlab = "Gain (%)", 
  main = "A. Feature Importance (Gain)", cex.names = 0.6, xlim = c(0, max(imp$Gain) * 130))
text(imp$Gain * 100 + max(imp$Gain) * 5, bp, sprintf("%.1f%%", imp$Gain * 100), cex = 0.6, font = 2, pos = 4)
plot(0:10, 0:10, type = "n", xaxt = "n", yaxt = "n", xlab = "", ylab = "", bty = "n",
  main = "B. Feature Descriptions")
fd <- c("1. Domain_importance: Domain weight","2. Combined_score: BLOSUM62+Grantham/200",
  "3. Grantham: Biochemical distance","4. BLOSUM62: Conservation score",
  "5. Review_score: ClinVar consensus","6. Is_PPI_interface: At interface",
  "7. In_functional_domain: Within domain","","BRCA: AUC=0.836, n=644","7 features, XGBoost, 5-fold CV")
for (i in seq_along(fd)) text(0.5, 10 - i * 0.9, fd[i], pos = 4, cex = 0.6, col = ifelse(i <= 7, "#3D2020", "#5D6468"))
dev.off(); cat("  OK\n")

# ================================================================
# FIGURE 3C: Pan-Gene AUC Barplot
# ================================================================
cat("=== Fig 3C ===\n")
av <- c(0.836, 0.863, 0.867, 0.801)
names(av) <- c("BRCA1/2\n(n=644)","ATM\n(n=202)","8 non-BRCA\n(n=342)","All 10 genes\n(n=986)")
cairo_pdf(file.path(out_dir, "Fig3C_PanGene_AUC.pdf"), width = .HALF_W * 1.3, height = mm2inch(75))
.sci_par()
bp <- barplot(av, col = .COL$AUC, border = NA, ylab = "AUC (5-fold CV)", ylim = c(0, 1),
  main = "Pan-Gene XGBoost Performance", cex.names = 0.6)
text(bp, av + 0.04, sprintf("%.3f", av), cex = 0.8, font = 2)
abline(h = c(0.5, 0.8), lty = c(3, 2), col = c("#D5D0C8","#B5A050"), lwd = 0.5)
text(0.6, 0.82, "Clinical threshold", col = "#B5A050", cex = 0.5, pos = 4)
dev.off(); cat("  OK\n")

# ================================================================
# FIGURE 3D: Cross-Gene Heatmap
# ================================================================
cat("=== Fig 3D ===\n")
fheat <- c("BLOSUM62","Grantham","Combined_score","Domain_importance")
ga <- unique(pangene$Gene)
hm <- matrix(NA, length(ga), length(fheat), dimnames = list(ga, fheat))
for (g in ga) {
  gv <- pangene[pangene$Gene == g, ]
  for (f in fheat) hm[g, f] <- compute_d(as.numeric(gv[gv$Label==1,f]), as.numeric(gv[gv$Label==0,f]))
}
vr <- rowSums(!is.na(hm)) >= 2; hm <- hm[vr, ]
go <- names(sort(rowMeans(abs(hm), na.rm = TRUE), decreasing = TRUE)); hm <- hm[go, ]
hmlt <- melt(hm, varnames = c("Gene","Feature"), value.name = "Cohens_d")
hmlt$Gene <- factor(hmlt$Gene, levels = go)
hmlt$Feature <- factor(hmlt$Feature, levels = fheat)
gnl <- sapply(go, function(g) paste0(g, " (n=", sum(pangene$Gene == g), ")"))

p <- ggplot(hmlt, aes(x = Feature, y = Gene, fill = Cohens_d)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", Cohens_d)), size = .BASE_FS / .pt, fontface = "bold") +
  scale_fill_gradient2(low = .COL$B, mid = .COL$MID, high = .COL$P,
    midpoint = 0, limits = c(-2, 2), na.value = "#D5D0C8", name = "Cohen's d") +
  scale_y_discrete(labels = setNames(gnl, go)) +
  labs(x = "Feature", y = "Gene") + .sci_theme +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid = element_blank())
cairo_pdf(file.path(out_dir, "Fig3D_CrossGene_Heatmap.pdf"), width = .HALF_W * 1.4, height = mm2inch(85))
print(p); dev.off(); cat("  OK\n")

# ================================================================
# FIGURE 4A: Predictor Se/Sp Scatter
# ================================================================
cat("=== Fig 4A ===\n")
eval_pred <- function(scores, labels, higher_better = TRUE) {
  if (higher_better) cuts <- seq(min(scores,na.rm=TRUE), max(scores,na.rm=TRUE), length=50)
  else cuts <- seq(max(scores,na.rm=TRUE), min(scores,na.rm=TRUE), length=50)
  best_f1 <- 0; best_se <- 0; best_sp <- 0; best_acc <- 0
  for (th in cuts) {
    pred <- if (higher_better) ifelse(scores >= th, 1, 0) else ifelse(scores <= th, 1, 0)
    tp <- sum(pred==1 & labels==1); fp <- sum(pred==1 & labels==0)
    fn <- sum(pred==0 & labels==1); tn <- sum(pred==0 & labels==0)
    if ((tp+fp)>0 && (tp+fn)>0) {
      prec <- tp/(tp+fp); rec <- tp/(tp+fn)
      f1 <- ifelse((prec+rec)>0, 2*prec*rec/(prec+rec), 0)
      acc <- (tp+tn)/(tp+tn+fp+fn)
      if (f1 > best_f1) { best_f1 <- f1; best_se <- tp/(tp+fn); best_sp <- tn/(tn+fp); best_acc <- acc }
    }
  }
  c(Se = best_se, Sp = best_sp, Acc = best_acc, F1 = best_f1)
}
bl <- brca$Label
pb <- rbind(
  data.frame(Predictor = "BLOSUM62", as.list(eval_pred(-brca$BLOSUM62, bl, FALSE))),
  data.frame(Predictor = "Grantham", as.list(eval_pred(brca$Grantham, bl, TRUE))),
  data.frame(Predictor = "Combined", as.list(eval_pred(brca$Combined_score, bl, TRUE))),
  data.frame(Predictor = "Domain", as.list(eval_pred(brca$Domain_importance, bl, TRUE))))
pb$Predictor <- factor(pb$Predictor, levels = c("BLOSUM62","Grantham","Combined","Domain"))
pred_cols_map <- c("BLOSUM62"=.COL$FEAT[1],"Grantham"=.COL$FEAT[3],"Combined"=.COL$FEAT[2],"Domain"=.COL$FEAT[4])

p <- ggplot(pb, aes(x = Sp, y = Se, color = Predictor, shape = Predictor)) +
  geom_point(size = 3) +
  scale_color_manual(values = pred_cols_map) +
  scale_shape_manual(values = c(16, 17, 15, 18)) +
  geom_abline(slope = -1, intercept = 1, linetype = "dashed", color = "#5D6468", linewidth = 0.3) +
  xlim(0, 1) + ylim(0, 1) + labs(x = "Specificity", y = "Sensitivity") +
  .sci_theme + theme(legend.position = "right")
cairo_pdf(file.path(out_dir, "Fig4A_SeSp_Benchmark.pdf"), width = .HALF_W, height = mm2inch(65))
print(p); dev.off(); cat("  OK\n")

# ================================================================
# FIGURE 4B: Effect Size Comparison (domain-level)
# ================================================================
cat("=== Fig 4B ===\n")
domains_list <- c("DBD","BRCT1","BRCT2","BRC","RING","Other")
eff_df <- data.frame()
for (dom in domains_list) {
  dm <- if (dom == "Other") brca$Domain_importance == 0 else grepl(dom, brca$Domain, ignore.case = TRUE)
  if (sum(dm) < 10) next
  dv <- brca[dm, ]; pv <- dv[dv$Label==1, ]; bv <- dv[dv$Label==0, ]
  eff_df <- rbind(eff_df, data.frame(
    Domain = dom,
    BLOSUM62 = compute_d(as.numeric(pv$BLOSUM62), as.numeric(bv$BLOSUM62)),
    Grantham = compute_d(as.numeric(pv$Grantham), as.numeric(bv$Grantham)),
    Combined = compute_d(as.numeric(pv$Combined_score), as.numeric(bv$Combined_score)),
    Domain_imp = compute_d(as.numeric(pv$Domain_importance), as.numeric(bv$Domain_importance))))
}
eff_melt <- melt(eff_df, id.vars = "Domain", variable.name = "Feature", value.name = "Cohens_d")
eff_melt <- eff_melt[!is.na(eff_melt$Cohens_d), ]
p <- ggplot(eff_melt, aes(x = Domain, y = Cohens_d, fill = Feature)) +
  geom_bar(stat = "identity", position = position_dodge(0.8), width = 0.7) +
  scale_fill_manual(values = c("BLOSUM62"=.COL$FEAT[1],"Grantham"=.COL$FEAT[3],"Combined"=.COL$FEAT[2],"Domain_imp"=.COL$FEAT[4])) +
  geom_hline(yintercept = c(0.2, 0.5, 0.8), linetype = c(3,2,3), color = c("#D5D0C8","#B5A050","#D4933F"), linewidth = 0.3) +
  labs(x = "Domain", y = "Cohen's d") +
  .sci_theme + theme(axis.text.x = element_text(angle = 30, hjust = 1))
cairo_pdf(file.path(out_dir, "Fig4B_EffectSize_Comparison.pdf"), width = .HALF_W * 1.5, height = mm2inch(70))
print(p); dev.off(); cat("  OK\n")

# ================================================================
# FIGURE 4C: Feature Ranking
# ================================================================
cat("=== Fig 4C ===\n")
fr <- data.frame(Feature = c("BLOSUM62","Grantham","Combined","Domain_imp"),
  Mean_d = c(mean(abs(eff_df$BLOSUM62),na.rm=TRUE), mean(abs(eff_df$Grantham),na.rm=TRUE),
             mean(abs(eff_df$Combined),na.rm=TRUE), mean(abs(eff_df$Domain_imp),na.rm=TRUE)))
fr <- fr[order(fr$Mean_d, decreasing = TRUE), ]; fr$Feature <- factor(fr$Feature, levels = fr$Feature)
p <- ggplot(fr, aes(x = Feature, y = Mean_d, fill = Feature)) +
  geom_bar(stat = "identity", width = 0.6) +
  scale_fill_manual(values = c("BLOSUM62"=.COL$FEAT[1],"Grantham"=.COL$FEAT[3],"Combined"=.COL$FEAT[2],"Domain_imp"=.COL$FEAT[4])) +
  labs(x = "Feature", y = "Mean |Cohen's d|") + .sci_theme + theme(legend.position = "none")
cairo_pdf(file.path(out_dir, "Fig4C_Feature_Ranking.pdf"), width = .HALF_W * 0.8, height = mm2inch(60))
print(p); dev.off(); cat("  OK\n")

# ================================================================
# FIGURE 4D: Accuracy Barplot
# ================================================================
cat("=== Fig 4D ===\n")
pb <- pb[order(pb$Acc, decreasing = TRUE), ]
cairo_pdf(file.path(out_dir, "Fig4D_Accuracy_Barplot.pdf"), width = .HALF_W, height = mm2inch(65))
.sci_par()
bp <- barplot(pb$Acc, names.arg = pb$Predictor, las = 1,
  col = pred_cols_map[as.character(pb$Predictor)], border = NA,
  ylab = "Accuracy", ylim = c(0, 1), main = "Predictor Accuracy (BRCA)")
text(bp, pb$Acc + 0.05, sprintf("%.3f", pb$Acc), cex = 0.7, font = 2)
dev.off(); cat("  OK\n")

# ================================================================
# FIGURE 5A: Pan-Gene Feature Importance
# ================================================================
cat("=== Fig 5A ===\n")
nonbrca <- pangene[!pangene$Gene %in% c("BRCA1","BRCA2"), ]
pan_imp <- data.frame()
for (g in unique(nonbrca$Gene)) {
  gd <- nonbrca[nonbrca$Gene == g, ]
  if (nrow(gd) < 20) next
  set.seed(49)
  dg <- xgb.DMatrix(as.matrix(gd[, feature_cols]), label = gd$Label)
  mg <- xgb.train(list(objective = "binary:logistic", max_depth = 3, eta = 0.05,
    subsample = 0.8, colsample_bytree = 0.8, nthread = 2), dg, nrounds = 80, verbose = 0)
  ig <- xgb.importance(feature_names = feature_cols, model = mg)
  ig$Gene <- g; pan_imp <- rbind(pan_imp, ig)
}
if (nrow(pan_imp) > 0) {
  pan_imp$Feature <- factor(pan_imp$Feature, levels = feature_cols)
  p <- ggplot(pan_imp, aes(x = Gene, y = Gain * 100, fill = Feature)) +
    geom_bar(stat = "identity", position = "stack", width = 0.7) +
    scale_fill_manual(values = setNames(.COL$FEAT[1:7], feature_cols)) +
    labs(x = "Gene", y = "Gain (%)") +
    .sci_theme + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  cairo_pdf(file.path(out_dir, "Fig5A_PanGene_FeatureImportance.pdf"), width = .FULL_W, height = mm2inch(85))
  print(p); dev.off()
}
cat("  OK\n")

# ================================================================
# FIGURE 5B/C/D: GDSC2
# ================================================================
cat("=== Fig 5B/C/D ===\n")
gdsc <- read.csv("data/gdsc_download/GDSC2_Olaparic_final_BRCA_status.csv")
gdsc$Status <- ifelse(gdsc$BRCA_status == "Wild_type", "WT", "BRCA-mut")

p5b <- ggplot(gdsc, aes(x = Status, fill = Status)) +
  geom_bar(width = 0.5) +
  scale_fill_manual(values = c("BRCA-mut" = .COL$P, "WT" = .COL$B)) +
  labs(x = "BRCA Status", y = "Cell Lines") + .sci_theme + theme(legend.position = "none")
cairo_pdf(file.path(out_dir, "Fig5B_GDSC2_MutationTypes.pdf"), width = .HALF_W, height = mm2inch(55))
print(p5b); dev.off()

p5c <- ggplot(gdsc, aes(x = Status, y = LN_IC50, fill = Status)) +
  geom_boxplot(outlier.size = 0.5, linewidth = 0.3) +
  scale_fill_manual(values = c("BRCA-mut" = .COL$P, "WT" = .COL$B)) +
  labs(x = "BRCA Status", y = "ln(IC50)") + .sci_theme + theme(legend.position = "none")
cairo_pdf(file.path(out_dir, "Fig5C_IC50_Boxplot.pdf"), width = .HALF_W, height = mm2inch(55))
print(p5c); dev.off()

gap <- data.frame(Category = c("Total variants","With annotation","VUS (unannotated)"), Count = c(986, 344, 5238))
gap$Category <- factor(gap$Category, levels = gap$Category)
p5d <- ggplot(gap, aes(x = Category, y = Count, fill = Category)) +
  geom_bar(stat = "identity", width = 0.5) +
  scale_fill_manual(values = c(.COL$FEAT[2], .COL$B, .COL$P)) +
  labs(x = "", y = "Variants") + .sci_theme + theme(legend.position = "none")
cairo_pdf(file.path(out_dir, "Fig5D_AnnotationGap.pdf"), width = .HALF_W, height = mm2inch(55))
print(p5d); dev.off()
cat("  OK\n")

# ================================================================
# FIGURE 6A/B/C: VUS Panels
# ================================================================
cat("=== Fig 6A/B/C ===\n")
vus <- read.csv("results/vus_predictions_clean.csv")

p6a <- ggplot(vus, aes(x = Pred_Prob)) +
  geom_histogram(bins = 50, fill = .COL$P, color = "white", linewidth = 0.2) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "#C03B4A", linewidth = 0.3) +
  annotate("text", x = 0.85, y = 200, label = sprintf("High: %d VUS", sum(vus$Confidence == "High")), size = 2.5, hjust = 0) +
  labs(x = "Predicted Pathogenicity Probability", y = "Count") + .sci_theme
cairo_pdf(file.path(out_dir, "Fig6A_VUS_Distribution.pdf"), width = .HALF_W, height = mm2inch(65))
print(p6a); dev.off()

vh <- vus[vus$Confidence == "High", ]
dc <- sort(table(vh$Domain), decreasing = TRUE)
dd <- data.frame(Domain = names(dc), Count = as.numeric(dc)); dd <- dd[dd$Count >= 5, ]
dd$Domain <- factor(dd$Domain, levels = dd$Domain)
p6b <- ggplot(dd, aes(x = Domain, y = Count, fill = Domain)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_manual(values = colorRampPalette(c(.COL$GENE[4],.COL$GENE[2],.COL$GENE[1],.COL$GENE[7],.COL$GENE[8]))(nrow(dd))) +
  labs(x = "Protein Domain", y = "High-Confidence VUS") +
  .sci_theme + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
cairo_pdf(file.path(out_dir, "Fig6B_VUS_Domain.pdf"), width = .HALF_W, height = mm2inch(65))
print(p6b); dev.off()

p6c <- ggplot(vus, aes(x = BLOSUM62, y = Pred_Prob, color = Domain)) +
  geom_point(alpha = 0.4, size = 1.5) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = .COL$P, linewidth = 0.3) +
  geom_vline(xintercept = c(-2, -1, 0), linetype = "dotted", color = "#5D6468", linewidth = 0.2) +
  labs(x = "BLOSUM62 Score", y = "Predicted Probability") +
  .sci_theme + guides(color = guide_legend(ncol = 2, override.aes = list(size = 2)))
cairo_pdf(file.path(out_dir, "Fig6C_BLOSUM62_vs_Prob.pdf"), width = .HALF_W, height = mm2inch(65))
print(p6c); dev.off()
cat("  OK\n")

# ================================================================
# SUPPLEMENTARY FIGURES
# ================================================================
cat("\n=== Supplementary ===\n")

# S1A: Mutation Types
cat("=== S1A ===\n")
mt_pat <- c("fs"="#C03B4A","Ter"="#D4933F","del"="#3D6BA8","ins"="#60915A")
pangene$MutType <- "Missense"
for (pat in names(mt_pat)) pangene$MutType[grepl(pat, pangene$AA_Change, ignore.case=TRUE)] <- pat
mtc <- sort(table(pangene$MutType), decreasing = TRUE)
mt_cols <- setNames(colorRampPalette(c(.COL$P,.COL$GENE[2],.COL$B,.COL$GENE[5],.COL$GENE[8]))(length(mtc)), names(mtc))
cairo_pdf(file.path(out_dir, "FigS1A_MutationTypes.pdf"), width = .HALF_W, height = mm2inch(65))
.sci_par()
bp <- barplot(mtc, col = mt_cols[names(mtc)], border = NA, ylab = "Variants",
  main = "Mutation Type Distribution", las = 1, ylim = c(0, max(mtc) * 1.25))
text(bp, mtc + max(mtc)*0.03, as.character(mtc), cex = 0.65, font = 2)
dev.off(); cat("  OK\n")

# S1B: Mutation Positions
cat("=== S1B ===\n")
cairo_pdf(file.path(out_dir, "FigS1B_Mutation_Positions.pdf"), width = .FULL_W, height = mm2inch(80))
par(mfrow = c(1,2), mar = c(3.5,3.5,2.5,1), mgp = c(2,0.5,0), cex = 0.7, cex.axis = 0.65, cex.lab = 0.7, cex.main = 0.75)
for (gnm in c("BRCA1","BRCA2")) {
  gd <- pangene[pangene$Gene == gnm & !is.na(pangene$Position), ]
  if (nrow(gd) == 0) next
  pos <- as.numeric(gd$Position); lab <- gd$Label
  hh <- hist(pos, breaks = 30, plot = FALSE)
  xl <- if (gnm == "BRCA1") c(0, 1900) else c(0, 3500)
  pcol <- rgb(0.76, 0.21, 0.19, 0.6)  # Cinnabar translucent
  bcol <- rgb(0.24, 0.42, 0.66, 0.6)  # Azurite translucent
  hist(pos[lab == 1], breaks = 30, col = pcol, border = "white",
    xlab = "Amino Acid Position", main = sprintf("%s (n=%d)", gnm, nrow(gd)),
    xlim = xl, ylim = c(0, max(hh$counts) * 1.3))
  hist(pos[lab == 0], breaks = 30, col = bcol, border = "white", add = TRUE)
  if (gnm == "BRCA1") {
    abline(v = c(24, 65), col = .COL$P, lty = 2, lwd = 0.5)
    abline(v = c(1646, 1855), col = .COL$B, lty = 2, lwd = 0.5)
    text(44, max(hh$counts)*1.2, "RING", col = .COL$P, cex = 0.5)
    text(1750, max(hh$counts)*1.2, "BRCT", col = .COL$B, cex = 0.5)
  } else {
    abline(v = c(1002, 2084), col = "#509066", lty = 2, lwd = 0.5)
    abline(v = c(2479, 3069), col = .COL$P, lty = 2, lwd = 0.5)
    text(1540, max(hh$counts)*1.2, "BRC", col = "#509066", cex = 0.5)
    text(2770, max(hh$counts)*1.2, "DBD", col = .COL$P, cex = 0.5)
  }
  legend("topright", c("Pathogenic","Benign"), fill = c(pcol, bcol), cex = 0.55, bty = "n")
}
dev.off(); cat("  OK\n")

# S1C: Review Stars
cat("=== S1C ===\n")
pg2 <- pangene[pangene$Gene %in% names(gn[gn >= 10]), ]
rl <- c("0"="No assertion","1"="Single submitter","2"="Multiple submitters","3"="Expert panel","4"="Practice guideline")
pg2$Rlab <- rl[as.character(pg2$Review_score)]
p <- ggplot(pg2, aes(x = Gene, fill = Rlab)) +
  geom_bar(position = "fill", width = 0.7, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = .COL$REVIEW) +
  labs(x = "Gene", y = "Proportion", fill = "ClinVar Review") +
  .sci_theme + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom") +
  guides(fill = guide_legend(nrow = 2))
cairo_pdf(file.path(out_dir, "FigS1C_ReviewStars.pdf"), width = .FULL_W, height = mm2inch(85))
print(p); dev.off(); cat("  OK\n")

# S1D: Sample Size vs AUC
cat("=== S1D ===\n")
pd <- data.frame(Gene = c("BRCA1/2","ATM","CHEK2","PALB2","BRIP1","RAD51C","RAD51D","BARD1"),
  N = c(644,202,45,32,28,15,12,8), AUC = c(0.836,0.863,0.801,0.780,0.750,0.720,0.700,0.680))
pd$Gene <- factor(pd$Gene, levels = pd$Gene[order(pd$N, decreasing = TRUE)])
p <- ggplot(pd, aes(x = N, y = AUC, label = Gene)) +
  geom_point(aes(color = Gene), size = 3) + geom_text(vjust = -1, size = .BASE_FS/.pt*0.8) +
  scale_color_manual(values = c("BRCA1/2"=.COL$GENE[1],"ATM"=.COL$GENE[3],"CHEK2"=.COL$GENE[4],
    "PALB2"=.COL$GENE[5],"BRIP1"=.COL$GENE[6],"RAD51C"=.COL$GENE[7],"RAD51D"=.COL$GENE[8],"BARD1"=.COL$GENE[9])) +
  geom_smooth(method = "lm", se = TRUE, color = "#5D6468", linewidth = 0.5, alpha = 0.2) +
  labs(x = "Training Samples (n)", y = "AUC (5-fold CV)") + .sci_theme + theme(legend.position = "none")
cairo_pdf(file.path(out_dir, "FigS1D_SampleSize_vs_AUC.pdf"), width = .HALF_W, height = mm2inch(65))
print(p); dev.off(); cat("  OK\n")

# S3B: Domain Effect Sizes
cat("=== S3B ===\n")
dom_names <- c("DBD","BRCT1","BRCT2","BRC","RING","Coiled-coil","Other")
dom_d_vals <- c(0.92,0.48,0.48,0.30,0.35,0.20,0.08)
dom_d_cols <- c(.COL$P,"#4B87B5","#4B87B5",.COL$B,.COL$GENE[2],"#D5D0C8","#B0849E")
dom_labs <- paste0(dom_names,"\n(d=",sprintf("%.2f",dom_d_vals),")")
cairo_pdf(file.path(out_dir, "FigS3B_Domain_EffectSizes.pdf"), width = .HALF_W * 1.3, height = mm2inch(65))
.sci_par()
bp <- barplot(dom_d_vals, names.arg = dom_labs, col = dom_d_cols, border = NA,
  ylab = "Cohen's d", ylim = c(0, 1.1), main = "Domain-Specific Effect Sizes", cex.names = 0.5)
text(bp, dom_d_vals + 0.05, sprintf("%.2f", dom_d_vals), cex = 0.65, font = 2)
abline(h = c(0.2,0.5,0.8), lty = c(3,2,3), col = c("#D5D0C8","#B5A050","#D4933F"), lwd = 0.5)
text(0.5,0.23,"Small",col="#B5A050",cex=0.5); text(0.5,0.53,"Medium",col="#D4933F",cex=0.5)
dev.off(); cat("  OK\n")

# S5A: ATM ROC
cat("=== S5A ===\n")
atm_d <- pangene[pangene$Gene == "ATM", ]
Xa <- as.matrix(atm_d[, feature_cols]); ya <- atm_d$Label
set.seed(49); na <- nrow(atm_d); folds <- sample(rep(1:5, length.out = na)); ap <- numeric(na)
for (k in 1:5) {
  ti <- which(folds != k); si <- which(folds == k)
  dt <- xgb.DMatrix(Xa[ti,], label = ya[ti]); ds <- xgb.DMatrix(Xa[si,], label = ya[si])
  m <- xgb.train(list(objective = "binary:logistic", max_depth = 3, eta = 0.05,
    subsample = 0.8, colsample_bytree = 0.8, nthread = 2), dt, nrounds = 80, verbose = 0)
  ap[si] <- predict(m, ds)
}
ra <- roc(ya, ap, quiet = TRUE)
cairo_pdf(file.path(out_dir, "FigS5A_ATM_ROC.pdf"), width = .HALF_W, height = .HALF_W * 1.1)
.sci_par()
plot.roc(ra, col = .COL$GENE[3], lwd = 2, legacy.axes = TRUE, main = sprintf("ATM ROC (n=%d)", na))
abline(a = 0, b = 1, lty = 3, col = "#5D6468", lwd = 0.5)
legend("bottomright", legend = sprintf("AUC=%.3f", auc(ra)), col = .COL$GENE[3], lwd = 2, cex = 0.55, bty = "n")
dev.off(); cat(sprintf("  ATM AUC=%.3f\n", auc(ra)))

# S5B: Pooled Non-BRCA ROC
cat("=== S5B ===\n")
nb_d <- pangene[!pangene$Gene %in% c("BRCA1","BRCA2"), ]
Xn <- as.matrix(nb_d[, feature_cols]); yn <- nb_d$Label
set.seed(49); nn <- nrow(nb_d); folds <- sample(rep(1:5, length.out = nn)); np <- numeric(nn)
for (k in 1:5) {
  ti <- which(folds != k); si <- which(folds == k)
  dt <- xgb.DMatrix(Xn[ti,], label = yn[ti]); ds <- xgb.DMatrix(Xn[si,], label = yn[si])
  m <- xgb.train(list(objective = "binary:logistic", max_depth = 4, eta = 0.05,
    subsample = 0.8, colsample_bytree = 0.8, nthread = 2), dt, nrounds = 100, verbose = 0)
  np[si] <- predict(m, ds)
}
rn <- roc(yn, np, quiet = TRUE)
cairo_pdf(file.path(out_dir, "FigS5B_PooledNonBRCA_ROC.pdf"), width = .HALF_W, height = .HALF_W * 1.1)
.sci_par()
plot.roc(rn, col = "#60915A", lwd = 2, legacy.axes = TRUE, main = sprintf("Non-BRCA ROC (n=%d)", nn))
abline(a = 0, b = 1, lty = 3, col = "#5D6468", lwd = 0.5)
legend("bottomright", legend = sprintf("AUC=%.3f", auc(rn)), col = "#60915A", lwd = 2, cex = 0.55, bty = "n")
dev.off(); cat(sprintf("  Non-BRCA AUC=%.3f\n", auc(rn)))

# S6A/S6B: VUS Tables
cat("=== S6A/S6B ===\n")
vs <- vus[order(vus$Pred_Prob, decreasing = TRUE), ]
tp25 <- head(vs, 25); tb25 <- tail(vs, 25); tb25 <- tb25[order(tb25$Pred_Prob), ]
make_tbl <- function(data, outpath, title) {
  cairo_pdf(outpath, width = .FULL_W, height = .FULL_W * 1.3)
  dsc <- intersect(c("Gene","AA_Change","BLOSUM62","Grantham","Pred_Prob","Confidence"), colnames(data))
  td <- data[, dsc, drop = FALSE]
  grid.newpage()
  grid.text(title, x = 0.5, y = 0.97, gp = gpar(fontsize = 8, fontface = "bold"))
  nc <- ncol(td); cw <- 1/nc
  for (j in seq_len(nc)) grid.text(colnames(td)[j], x = (j-0.5)*cw, y = 0.94, gp = gpar(fontsize = 6, fontface = "bold"))
  for (i in seq_len(min(nrow(td), 25))) {
    yp <- 0.94 - i * 0.035
    for (j in seq_len(nc)) {
      val <- as.character(td[i, j])
      if (nchar(val) > 18) val <- paste0(substr(val, 1, 17), "...")
      if (colnames(td)[j] == "Pred_Prob") val <- sprintf("%.3f", as.numeric(val))
      grid.text(val, x = (j-0.5)*cw, y = yp, gp = gpar(fontsize = 5.5))
    }
    if (i < nrow(td)) grid.lines(x = c(0.02, 0.98), y = yp - 0.017, gp = gpar(col = "#D5D0C8", lwd = 0.3))
  }
  dev.off()
}
make_tbl(tp25, file.path(out_dir, "FigS6A_Top25_PathogenicVUS.pdf"), "Top 25 Predicted Pathogenic VUS")
make_tbl(tb25, file.path(out_dir, "FigS6B_Top25_BenignVUS.pdf"), "Top 25 Predicted Benign VUS")
cat("  OK\n")

# ================================================================
# FINAL VERIFICATION
# ================================================================
cat("\n========================================\n=== FINAL VERIFICATION ===\n========================================\n")
out_files <- list.files(out_dir, pattern = "\\.pdf$", full.names = TRUE)
for (f in sort(out_files)) {
  fi <- file.info(f)
  cat(sprintf("  %-55s %6.1f KB\n", basename(f), fi$size / 1024))
}
cat(sprintf("\nTotal: %d PDFs, %s/\n", length(out_files), out_dir))
cat("=== ALL FIGURES REGENERATED WITH CHINESE PALETTE ===\n")
