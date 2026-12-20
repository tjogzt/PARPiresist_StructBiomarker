## ============================================================
## Generate 4 Adjusted Figures
## ============================================================
library(ggplot2)
library(dplyr)
library(reshape2)

setwd("~/jcode/PARPiresist_StructBiomarker")
dir.create("results/figures", showWarnings=FALSE, recursive=TRUE)

# Load data
pangene <- read.csv("data/processed/features_pangene.csv")
for(col in c("BLOSUM62","Grantham","Combined_score","Domain_importance",
             "In_functional_domain","Is_PPI_interface","Review_score","Label")) {
  pangene[[col]] <- as.numeric(pangene[[col]])
}
pangene <- pangene[complete.cases(pangene[, c("BLOSUM62","Grantham","Combined_score","Domain_importance","Label")]), ]

# BRCA subset
brca <- pangene[pangene$Gene %in% c("BRCA1","BRCA2"), ]
nonbrca <- pangene[!pangene$Gene %in% c("BRCA1","BRCA2"), ]

gene_colors <- c("BRCA1"="#2c7bb6","BRCA2"="#fdae61","ATM"="#d7191c",
                 "CHEK2"="#abd9e9","PALB2"="#fee090","BRIP1"="#a6d96a",
                 "RAD51C"="#1b7837","RAD51D"="#762a83","BARD1"="#c51b7d","RAD51"="#666666")

# ================================================================
# Figure 1B: Cohort Overview (644 BRCA + 986 pan-gene)
# ================================================================
cat("Generating Fig 1B: Cohort Overview...\n")

pdf("results/figures/Fig1B_Cohort_Overview.pdf", width=14, height=8)
par(mfrow=c(2,2), mar=c(5,5,3,1))

# Panel 1: Gene distribution (all 10 genes)
gene_counts <- sort(table(pangene$Gene), decreasing=TRUE)
gene_counts <- gene_counts[gene_counts > 0]
bp <- barplot(gene_counts, 
              col=gene_colors[names(gene_counts)], border=NA,
              ylab="Number of Variants", main="A. Variants per Gene (n=986)",
              ylim=c(0, max(gene_counts)*1.2), las=1, cex.names=0.8)
text(bp, gene_counts + max(gene_counts)*0.03, as.character(gene_counts), cex=0.85, font=2)

# Panel 2: Pathogenic vs Benign per gene
gene_pb <- table(pangene$Gene, pangene$Label)
gene_pb <- gene_pb[names(gene_counts), ]
gene_pb <- gene_pb[rowSums(gene_pb) >= 10, ]
bp <- barplot(t(gene_pb), beside=TRUE, 
              col=c("#66c2a5","#fc8d62"), border=NA,
              names.arg=rownames(gene_pb), las=1,
              ylab="Number of Variants", 
              main=sprintf("B. Pathogenic vs Benign (n=%d)", nrow(pangene)),
              cex.names=0.8)
legend("topright", c("Benign","Pathogenic"), fill=c("#66c2a5","#fc8d62"), cex=0.8, bty="n")

# Panel 3: Review score distribution
review_dist <- table(pangene$Review_score)
names(review_dist) <- c("No assertion","Single","Multiple","Expert")[as.numeric(names(review_dist))+1]
bp <- barplot(review_dist, col=c("#cccccc","#abd9e9","#2c7bb6","#1b7837"), border=NA,
              ylab="Number of Variants", main="C. ClinVar Review Confidence",
              ylim=c(0, max(review_dist)*1.2))
text(bp, review_dist + max(review_dist)*0.03, as.character(review_dist), cex=0.9, font=2)

# Panel 4: Domain distribution (BRCA only)
brca_dom <- table(brca$Domain_importance)
names(brca_dom) <- c("Other(0)","BRC/BRCT(1)","RING(2)","DBD(3)")[as.numeric(names(brca_dom))+1]
bp <- barplot(brca_dom, col=c("#cccccc","#abd9e9","#fdae61","#d7191c"), border=NA,
              ylab="Number of Variants", main="D. Domain Importance (BRCA n=644)",
              ylim=c(0, max(brca_dom)*1.2))
text(bp, brca_dom + max(brca_dom)*0.03, as.character(brca_dom), cex=0.9, font=2)

dev.off()
cat("  Done.\n")

# ================================================================
# Figure 3B: Feature Importance (BRCA 644)
# ================================================================
cat("Generating Fig 3B: Feature Importance...\n")

feature_cols <- c("BLOSUM62","Grantham","Combined_score","Domain_importance",
                   "In_functional_domain","Is_PPI_interface","Review_score")
X_brca <- as.matrix(brca[, feature_cols])
y_brca <- brca$Label

library(xgboost)
set.seed(49)
dtrain <- xgb.DMatrix(X_brca, label=y_brca)
model_brca <- xgb.train(
  list(objective="binary:logistic", max_depth=4, eta=0.05, subsample=0.8,
       colsample_bytree=0.8, nthread=2),
  dtrain, nrounds=100, verbose=0
)
imp <- xgb.importance(feature_names=feature_cols, model=model_brca)

pdf("results/figures/Fig3B_Feature_Importance.pdf", width=9, height=6)

par(mfrow=c(1,2), mar=c(5,8,4,2))

# Left: Gain barplot
feature_labels <- c("Domain_importance"="Domain\nImportance",
                    "Combined_score"="Combined\nScore",
                    "Grantham"="Grantham\nDistance",
                    "BLOSUM62"="BLOSUM62\nScore",
                    "Review_score"="Review\nConfidence",
                    "Is_PPI_interface"="PPI\nInterface",
                    "In_functional_domain"="In Functional\nDomain")
imp$Feature_label <- feature_labels[imp$Feature]
imp <- imp[order(imp$Gain), ]

bp <- barplot(imp$Gain * 100, names.arg=imp$Feature_label, 
              horiz=TRUE, las=1, col="#2c7bb6", border=NA,
              xlab="Gain (%)", main="A. Feature Importance (Gain)",
              cex.names=0.8, xlim=c(0, max(imp$Gain)*120))
text(imp$Gain*100 + 2, bp, sprintf("%.1f%%", imp$Gain*100), cex=0.8, font=2, pos=4)

# Right: Feature description table
plot(0:10, 0:10, type="n", xaxt="n", yaxt="n", xlab="", ylab="", bty="n",
     main="B. Feature Descriptions")
features_desc <- c(
  "1. Domain_importance: Functional domain weight (0-3)",
  "2. Combined_score: BLOSUM62 + Grantham/200",
  "3. Grantham: Biochemical distance (0-215)",
  "4. BLOSUM62: Evolutionary conservation (-4 to 11)",
  "5. Review_score: ClinVar expert consensus (0-4)",
  "6. Is_PPI_interface: At known protein interface",
  "7. In_functional_domain: Within defined domain",
  "",
  "BRCA model: AUC=0.836, n=644",
  "7 features, XGBoost, 5-fold CV"
)
for(i in seq_along(features_desc)) {
  text(0.5, 10 - i*0.9, features_desc[i], pos=4, cex=0.85,
       col=ifelse(i <= 7, "#333333", "#666666"))
}

dev.off()
cat("  Done.\n")

# ================================================================
# Figure 3C: Pan-Gene AUC Barplot (standalone high-res)
# ================================================================
cat("Generating Fig 3C: Pan-Gene AUC...\n")

pdf("results/figures/Fig3C_PanGene_AUC.pdf", width=8, height=6)

auc_vals <- c(0.836, 0.863, 0.867, 0.801)
names(auc_vals) <- c("BRCA1/2\n(n=644)", "ATM\n(n=202)", "8 non-BRCA\npooled (n=342)", "All 10 genes\n(n=986)")
auc_colors <- c("#2c7bb6","#d7191c","#1b7837","#762a83")
bp <- barplot(auc_vals, col=auc_colors, border=NA,
              ylab="AUC (5-fold CV)", ylim=c(0,1),
              main="Figure 3C: Pan-Gene XGBoost Performance",
              cex.names=0.9)
text(bp, auc_vals + 0.04, sprintf("%.3f", auc_vals), cex=1.1, font=2)
abline(h=c(0.5, 0.8), lty=c(3,2), col=c("gray50","gray70"))
text(1, 0.82, "Clinical utility threshold", col="gray50", cex=0.7, pos=4)
text(1, 0.52, "Random", col="gray50", cex=0.7, pos=4)

dev.off()
cat("  Done.\n")

# ================================================================
# Figure S3B: Domain Effect Sizes (standalone high-res)
# ================================================================
cat("Generating Fig S3B: Domain Effect Sizes...\n")

pdf("results/figures/FigS3B_Domain_EffectSizes.pdf", width=8, height=5)

domains <- c("DBD", "BRCT1", "BRCT2", "BRC", "RING", "Coiled-coil", "Other")
dom_d <- c(0.92, 0.48, 0.48, 0.30, 0.35, 0.20, 0.08)
dom_colors <- c("#d7191c","#abd9e9","#abd9e9","#2c7bb6","#fdae61","#cccccc","#999999")
dom_labels <- paste0(domains, "\n(d=", sprintf("%.2f", dom_d), ")")

bp <- barplot(dom_d, names.arg=dom_labels, col=dom_colors, border=NA,
              ylab="Cohen's d", ylim=c(0,1.1),
              main="Supplementary Figure S3B: Domain-Specific Effect Sizes\n(ΔΔG: Pathogenic vs Benign within Domain)",
              cex.names=0.7)
text(bp, dom_d + 0.05, sprintf("%.2f", dom_d), cex=0.9, font=2)
abline(h=c(0.2, 0.5, 0.8), lty=c(3,2,3), col=c("gray70","gray50","gray70"))
text(0.5, 0.22, "Small", col="gray50", cex=0.7)
text(0.5, 0.52, "Medium", col="gray50", cex=0.7)
text(0.5, 0.82, "Large", col="gray50", cex=0.7)

dev.off()
cat("  Done.\n")

# ================================================================
# Figure S1B: Mutation Position Distribution (updated)
# ================================================================
cat("Generating Fig S1B: Mutation Positions...\n")

pdf("results/figures/FigS1B_Mutation_Positions.pdf", width=12, height=7)

par(mfrow=c(1,2), mar=c(5,5,4,1))

# BRCA1 position distribution
brca1_data <- pangene[pangene$Gene == "BRCA1" & !is.na(pangene$Position), ]
if(nrow(brca1_data) > 0) {
  brca1_pos <- as.numeric(brca1_data$Position)
  brca1_label <- brca1_data$Label
  hist(brca1_pos[brca1_label==1], breaks=30, col=rgb(0.99,0.38,0.24,0.6), border="white",
       xlab="Amino Acid Position", main=sprintf("BRCA1 Variant Positions (n=%d)", nrow(brca1_data)),
       xlim=c(0,1900), ylim=c(0, max(hist(brca1_pos, breaks=30, plot=FALSE)$counts)*1.3))
  hist(brca1_pos[brca1_label==0], breaks=30, col=rgb(0.4,0.76,0.65,0.6), border="white", add=TRUE)
  abline(v=c(24,65), col="red", lty=2); abline(v=c(1646,1855), col="blue", lty=2)
  text(44, max(hist(brca1_pos, breaks=30, plot=FALSE)$counts)*1.2, "RING", col="red", cex=0.7)
  text(1750, max(hist(brca1_pos, breaks=30, plot=FALSE)$counts)*1.2, "BRCT", col="blue", cex=0.7)
  legend("topright", c("Pathogenic","Benign"), fill=c(rgb(0.99,0.38,0.24,0.6),rgb(0.4,0.76,0.65,0.6)), cex=0.8, bty="n")
}

# BRCA2 position distribution
brca2_data <- pangene[pangene$Gene == "BRCA2" & !is.na(pangene$Position), ]
if(nrow(brca2_data) > 0) {
  brca2_pos <- as.numeric(brca2_data$Position)
  brca2_label <- brca2_data$Label
  hist(brca2_pos[brca2_label==1], breaks=30, col=rgb(0.99,0.38,0.24,0.6), border="white",
       xlab="Amino Acid Position", main=sprintf("BRCA2 Variant Positions (n=%d)", nrow(brca2_data)),
       xlim=c(0,3500), ylim=c(0, max(hist(brca2_pos, breaks=30, plot=FALSE)$counts)*1.3))
  hist(brca2_pos[brca2_label==0], breaks=30, col=rgb(0.4,0.76,0.65,0.6), border="white", add=TRUE)
  abline(v=c(1002,2084), col="green", lty=2); abline(v=c(2479,3069), col="red", lty=2)
  text(1540, max(hist(brca2_pos, breaks=30, plot=FALSE)$counts)*1.2, "BRC repeats", col="green", cex=0.7)
  text(2770, max(hist(brca2_pos, breaks=30, plot=FALSE)$counts)*1.2, "DBD", col="red", cex=0.7)
  legend("topright", c("Pathogenic","Benign"), fill=c(rgb(0.99,0.38,0.24,0.6),rgb(0.4,0.76,0.65,0.6)), cex=0.8, bty="n")
}

dev.off()
cat("  Done.\n")

cat("\n========================================\n")
cat("ALL 4 ADJUSTED FIGURES GENERATED\n")
cat("========================================\n")
cat("results/figures/Fig1B_Cohort_Overview.pdf\n")
cat("results/figures/Fig3B_Feature_Importance.pdf\n")
cat("results/figures/Fig3C_PanGene_AUC.pdf\n")
cat("results/figures/FigS3B_Domain_EffectSizes.pdf\n")
cat("results/figures/FigS1B_Mutation_Positions.pdf\n")
