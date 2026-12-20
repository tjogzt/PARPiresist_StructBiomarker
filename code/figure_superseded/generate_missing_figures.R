## ============================================================
## Generate 5 Missing Figures for Manuscript
## ============================================================
library(ggplot2)
library(dplyr)
library(pROC)
library(xgboost)
library(reshape2)

setwd("~/jcode/PARPiresist_StructBiomarker")
dir.create("results/figures", showWarnings=FALSE, recursive=TRUE)

# Load data
pangene <- read.csv("data/processed/features_pangene.csv")
# Convert necessary columns to numeric
for(col in c("BLOSUM62","Grantham","Combined_score","Domain_importance",
             "In_functional_domain","Is_PPI_interface","Review_score","Label")) {
  pangene[[col]] <- as.numeric(pangene[[col]])
}
pangene <- pangene[complete.cases(pangene[, c("BLOSUM62","Grantham","Combined_score","Domain_importance","Label")]), ]

# Color palette for 10 genes
gene_colors <- c(
  "BRCA1"="#2c7bb6", "BRCA2"="#fdae61", "ATM"="#d7191c",
  "CHEK2"="#abd9e9", "PALB2"="#fee090", "BRIP1"="#a6d96a",
  "RAD51C"="#1b7837", "RAD51D"="#762a83", "BARD1"="#c51b7d",
  "RAD51"="#666666"
)

# ================================================================
# Figure 1D: 3 ROC Curves (Single ΔΔG + Multi Logistic + XGBoost)
# ================================================================
cat("Generating Fig 1D: ROC Comparison...\n")

pdf("results/figures/Fig1D_ROC_Comparison.pdf", width=8, height=7)

# We need prediction probabilities from the old models.
# For the 172-variant set, we have the DDG data.
# For the XGBoost, we have predictions in all_predictions_xgboost.csv

# Load old 172 features with DDG
features_172 <- read.csv("data/processed/features_172_variants.csv")
features_172$Label <- ifelse(features_172$outcome == 1, 1, 0)

# Single-variable DDG logistic (recompute ROC)
ddg_vals <- as.numeric(features_172$DDG_Precise)
ddg_vals[is.na(ddg_vals)] <- median(ddg_vals, na.rm=TRUE)
logit1 <- glm(Label ~ ddg_vals, data=features_172, family=binomial)
pred1 <- predict(logit1, type="response")
roc1 <- roc(features_172$Label, pred1, quiet=TRUE)

# Multi-variable DDG + Domain logistic
features_172$domain_imp <- as.numeric(features_172$Domain_importance)
features_172$in_domain <- as.numeric(features_172$In_functional_domain)
logit2 <- glm(Label ~ ddg_vals + domain_imp + in_domain, data=features_172, family=binomial)
pred2 <- predict(logit2, type="response")
roc2 <- roc(features_172$Label, pred2, quiet=TRUE)

# XGBoost predictions
xgb_preds <- read.csv("results/all_predictions_xgboost.csv")
roc3 <- roc(xgb_preds$true_label, xgb_preds$pred_prob, quiet=TRUE)

# Plot all 3 ROCs
plot.roc(roc1, col="#d7191c", lwd=2.5, lty=3,
         main="Figure 1D: ROC Comparison — BRCA Variant Classification",
         legacy.axes=TRUE)
lines.roc(roc2, col="#fdae61", lwd=2.5, lty=2)
lines.roc(roc3, col="#2c7bb6", lwd=3, lty=1)
abline(a=0, b=1, lty=3, col="gray60")

legend("bottomright",
       legend=c(sprintf("Single ΔΔG (AUC=%.3f)", auc(roc1)),
                sprintf("Multi-var Logistic (AUC=%.3f)", auc(roc2)),
                sprintf("XGBoost 7-Feature (AUC=%.3f)", auc(roc3))),
       col=c("#d7191c","#fdae61","#2c7bb6"),
       lwd=c(2.5,2.5,3), lty=c(3,2,1), cex=0.9, bty="n")

dev.off()
cat("  Done.\n")

# ================================================================
# Figure 2A: BLOSUM62 Boxplot — Pathogenic vs Benign by Gene
# ================================================================
cat("Generating Fig 2A: BLOSUM62 Distribution...\n")

pangene$Label_name <- ifelse(pangene$Label == 1, "Pathogenic", "Benign")
pangene$Gene <- factor(pangene$Gene, levels=names(sort(table(pangene$Gene), decreasing=TRUE)))

# Keep genes with >= 10 variants
gene_counts <- table(pangene$Gene)
valid_genes <- names(gene_counts[gene_counts >= 10])
pangene_plot <- pangene[pangene$Gene %in% valid_genes, ]

pdf("results/figures/Fig2A_BLOSUM62_Distribution.pdf", width=14, height=7)

p <- ggplot(pangene_plot, aes(x=Gene, y=BLOSUM62, fill=Label_name)) +
  geom_boxplot(outlier.alpha=0.3, width=0.7, position=position_dodge(0.8)) +
  scale_fill_manual(values=c("Benign"="#66c2a5", "Pathogenic"="#fc8d62")) +
  geom_hline(yintercept=0, linetype="dashed", color="gray50") +
  labs(title="Figure 2A: BLOSUM62 Substitution Score by Gene",
       subtitle="Evolutionary Conservation Distinguishes Pathogenic from Benign Variants",
       x="Gene", y="BLOSUM62 Score\n(negative = evolutionarily unfavorable)") +
  theme_minimal(base_size=13) +
  theme(axis.text.x=element_text(angle=45, hjust=1, size=11),
        legend.position="top")

# Add sample size labels
gene_n <- pangene_plot %>% group_by(Gene, Label_name) %>% summarise(n=n(), .groups="drop")
print(p)
dev.off()
cat("  Done.\n")

# ================================================================
# Figure 2B: Grantham Distance Boxplot
# ================================================================
cat("Generating Fig 2B: Grantham Distribution...\n")

pdf("results/figures/Fig2B_Grantham_Distribution.pdf", width=14, height=7)

p2 <- ggplot(pangene_plot, aes(x=Gene, y=Grantham, fill=Label_name)) +
  geom_boxplot(outlier.alpha=0.3, width=0.7, position=position_dodge(0.8)) +
  scale_fill_manual(values=c("Benign"="#66c2a5", "Pathogenic"="#fc8d62")) +
  geom_hline(yintercept=100, linetype="dashed", color="gray50") +
  labs(title="Figure 2B: Grantham Biochemical Distance by Gene",
       subtitle="Larger Distances Indicate More Disruptive Amino Acid Substitutions",
       x="Gene", y="Grantham Distance\n(higher = greater biochemical difference)") +
  theme_minimal(base_size=13) +
  theme(axis.text.x=element_text(angle=45, hjust=1, size=11),
        legend.position="top")
print(p2)
dev.off()
cat("  Done.\n")

# ================================================================
# Figure 2D: BLOSUM62 vs Prediction Probability Scatter (966 vars)
# ================================================================
cat("Generating Fig 2D: BLOSUM62 vs Prediction Probability...\n")

# Get XGBoost predictions for ALL pangene variants
feature_cols <- c("BLOSUM62","Grantham","Combined_score","Domain_importance",
                   "In_functional_domain","Is_PPI_interface","Review_score")
X_all <- as.matrix(pangene[, feature_cols])
y_all <- pangene$Label

# Train model on all data
set.seed(49)
dtrain_all <- xgb.DMatrix(X_all, label=y_all)
model_all <- xgb.train(
  list(objective="binary:logistic", max_depth=4, eta=0.05, subsample=0.8, 
       colsample_bytree=0.8, nthread=2),
  dtrain_all, nrounds=100, verbose=0
)

pangene$Pred_Prob <- predict(model_all, xgb.DMatrix(X_all))

pdf("results/figures/Fig2D_Scatter_BLOSUM62_vs_Prob.pdf", width=14, height=8)

# Panel A: Colored by Label
p3a <- ggplot(pangene, aes(x=BLOSUM62, y=Pred_Prob, color=Label_name)) +
  geom_point(alpha=0.5, size=2.5) +
  scale_color_manual(values=c("Benign"="#66c2a5","Pathogenic"="#fc8d62")) +
  geom_smooth(method="loess", se=TRUE, color="black", size=1) +
  geom_hline(yintercept=0.5, linetype="dashed", color="red") +
  geom_vline(xintercept=c(-2, -1, 0), linetype="dotted", color="gray60") +
  labs(title="Figure 2D: BLOSUM62 vs Predicted Pathogenicity Probability",
       subtitle="All 986 Variants Across 10 HRD Genes",
       x="BLOSUM62 Score", y="XGBoost Predicted Probability") +
  theme_minimal(base_size=13)

# Panel B: Colored by Gene
p3b <- ggplot(pangene, aes(x=BLOSUM62, y=Pred_Prob, color=Gene)) +
  geom_point(alpha=0.6, size=2) +
  scale_color_manual(values=gene_colors) +
  geom_hline(yintercept=0.5, linetype="dashed", color="red") +
  geom_vline(xintercept=c(-2, -1, 0), linetype="dotted", color="gray60") +
  labs(title="BLOSUM62 vs Predicted Probability — By Gene",
       x="BLOSUM62 Score", y="XGBoost Predicted Probability") +
  theme_minimal(base_size=13) +
  guides(color=guide_legend(ncol=2))

library(gridExtra)
grid.arrange(p3a, p3b, ncol=2)
dev.off()
cat("  Done.\n")

# ================================================================
# Figure 3D: Cross-Gene Effect Size Heatmap
# ================================================================
cat("Generating Fig 3D: Cross-Gene Effect Size Heatmap...\n")

# Compute Cohen's d per gene per feature
compute_cohens_d <- function(p_vals, b_vals) {
  if(length(p_vals) < 3 || length(b_vals) < 3) return(NA)
  (mean(p_vals) - mean(b_vals)) / sqrt((var(p_vals) + var(b_vals)) / 2)
}

features_heat <- c("BLOSUM62","Grantham","Combined_score","Domain_importance")
genes_heat <- unique(pangene$Gene)
heat_matrix <- matrix(NA, length(genes_heat), length(features_heat),
                      dimnames=list(genes_heat, features_heat))

for(g in genes_heat) {
  gv <- pangene[pangene$Gene == g, ]
  pv <- gv[gv$Label == 1, ]
  bv <- gv[gv$Label == 0, ]
  for(f in features_heat) {
    heat_matrix[g, f] <- compute_cohens_d(as.numeric(pv[[f]]), as.numeric(bv[[f]]))
  }
}

# Remove genes with all NA
valid_rows <- rowSums(!is.na(heat_matrix)) >= 2
heat_matrix <- heat_matrix[valid_rows, ]

# Order genes by mean |d|
gene_order <- names(sort(rowMeans(abs(heat_matrix), na.rm=TRUE), decreasing=TRUE))
heat_matrix <- heat_matrix[gene_order, ]

pdf("results/figures/Fig3D_CrossGene_Heatmap.pdf", width=10, height=7)

heat_melt <- melt(heat_matrix, varnames=c("Gene","Feature"), value.name="Cohens_d")
heat_melt$Gene <- factor(heat_melt$Gene, levels=gene_order)
heat_melt$Feature <- factor(heat_melt$Feature, levels=features_heat)

# Add sample size labels
gene_n_labels <- sapply(gene_order, function(g) {
  n <- sum(pangene$Gene == g)
  paste0(g, " (n=", n, ")")
})

p4 <- ggplot(heat_melt, aes(x=Feature, y=Gene, fill=Cohens_d)) +
  geom_tile(color="white", size=1) +
  geom_text(aes(label=sprintf("%.2f", Cohens_d)), size=4.5, fontface="bold") +
  scale_fill_gradient2(low="#66c2a5", mid="white", high="#fc8d62",
                       midpoint=0, limits=c(-2, 2), na.value="gray90",
                       name="Cohen's d") +
  scale_y_discrete(labels=setNames(gene_n_labels, gene_order)) +
  labs(title="Figure 3D: Cross-Gene Feature Effect Sizes",
       subtitle="Cohen's d: Pathogenic vs Benign per Gene per Feature",
       x="Feature", y="Gene") +
  theme_minimal(base_size=13) +
  theme(axis.text.x=element_text(angle=30, hjust=1),
        panel.grid=element_blank())
print(p4)
dev.off()
cat("  Done.\n")

cat("\n========================================\n")
cat("ALL 5 FIGURES GENERATED\n")
cat("========================================\n")
cat("results/figures/Fig1D_ROC_Comparison.pdf\n")
cat("results/figures/Fig2A_BLOSUM62_Distribution.pdf\n")
cat("results/figures/Fig2B_Grantham_Distribution.pdf\n")
cat("results/figures/Fig2D_Scatter_BLOSUM62_vs_Prob.pdf\n")
cat("results/figures/Fig3D_CrossGene_Heatmap.pdf\n")
