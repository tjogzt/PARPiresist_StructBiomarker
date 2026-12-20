## ============================================================
## Publication-Ready Figure Generation
## Publication-grade figure generation
## ============================================================

library(dplyr)
library(ggplot2)
library(pROC)
library(gridExtra)

setwd("~/jcode/PARPiresist_StructBiomarker")

# ---- Load Data ----
features <- read.csv("data/processed/features_scored.csv")
cv_results <- read.csv("results/cv_results_xgboost_644.csv")
importance <- read.csv("results/feature_importance_xgboost.csv")
comparison <- read.csv("results/model_comparison.csv")
all_preds <- read.csv("results/all_predictions_xgboost.csv")

# ---- Figure 1: Multi-panel Summary ----
dir.create("results/figures", showWarnings=FALSE, recursive=TRUE)

pdf("results/figures/Figure1_Summary.pdf", width=14, height=10)

par(mfrow=c(2,3), mar=c(4,4,3,1))

# A: BLOSUM62 distribution by label
boxplot(BLOSUM62 ~ Label_f, data=features %>% mutate(Label_f=factor(Label, labels=c("Benign","Pathogenic"))),
        col=c("#66c2a5", "#fc8d62"), ylab="BLOSUM62 Score",
        main=sprintf("A. BLOSUM62 Substitution Score\nCohen's d=%.2f, p<0.001", 0.724),
        cex.main=0.9)

# B: Grantham distribution
boxplot(Grantham ~ factor(Label, labels=c("Benign","Pathogenic")), data=features,
        col=c("#66c2a5", "#fc8d62"), ylab="Grantham Distance",
        main=sprintf("B. Grantham Biochemical Distance\nCohen's d=%.2f, p<0.001", 0.575),
        cex.main=0.9)

# C: ROC curve
roc_obj <- roc(all_preds$true_label, all_preds$pred_prob, quiet=TRUE)
plot.roc(roc_obj, col="#2c7bb6", lwd=2.5, 
         main=sprintf("C. ROC Curve (n=%d)\nAUC = %.3f ± %.3f", 
                      nrow(features), mean(cv_results$auc), sd(cv_results$auc)),
         cex.main=0.9, legacy.axes=TRUE)
abline(a=0, b=1, lty=2, col="gray70")

# D: Feature importance
imp_sorted <- importance[order(importance$Gain), ]
imp_sorted$Feature <- factor(imp_sorted$Feature, levels=imp_sorted$Feature)
barplot(imp_sorted$Gain * 100, names.arg=imp_sorted$Feature, 
        horiz=TRUE, las=1, col="#2c7bb6",
        xlab="Gain (%)", main="D. Feature Importance (Gain)",
        cex.main=0.9, cex.names=0.7)

# E: Model comparison
comp <- comparison
bar_heights <- comp$AUC
names(bar_heights) <- paste0(comp$Model, "\n(n=", comp$N, ")")
bar_colors <- c("#d7191c", "#fdae61", "#2c7bb6")
bp <- barplot(bar_heights, col=bar_colors, ylim=c(0,1),
              main="E. Model Performance Comparison\n(AUC)",
              ylab="AUC", cex.main=0.9, cex.names=0.65)
text(bp, bar_heights + 0.05, sprintf("%.3f", bar_heights), cex=0.8, font=2)
abline(h=0.5, lty=3, col="gray50")

# F: Sensitivity/Specificity comparison
sens_spec <- as.matrix(comp[, c("Sensitivity", "Specificity")])
rownames(sens_spec) <- comp$Model
barplot(t(sens_spec), beside=TRUE, col=c("#2c7bb6", "#d7191c"),
        ylim=c(0,1), main="F. Sensitivity vs Specificity",
        ylab="Rate", cex.main=0.9, cex.names=0.55,
        legend.text=c("Sensitivity", "Specificity"),
        args.legend=list(x="topright", cex=0.7))

dev.off()
cat("✅ Figure 1 saved: results/figures/Figure1_Summary.pdf\n")

# ---- Figure 2: Domain-specific Analysis ----
pdf("results/figures/Figure2_Domain_Analysis.pdf", width=12, height=8)

features_domain <- features %>%
  mutate(Label_name = case_when(Label==1 ~ "Pathogenic", Label==0 ~ "Benign"),
         Domain_group = case_when(
           Domain %in% c("BRCT1","BRCT2") ~ "BRCT",
           Domain %in% c("BRC1","BRC2","BRC3","BRC4","BRC5","BRC6","BRC7","BRC8") ~ "BRC",
           Domain == "DBD" ~ "DBD",
           Domain == "RING" ~ "RING",
           TRUE ~ "Other"
         ))

# A: Combined_score by domain
p1 <- ggplot(features_domain, aes(x=reorder(Domain_group, -Combined_score, median), 
                                   y=Combined_score, fill=Label_name)) +
  geom_boxplot(outlier.alpha=0.3, width=0.7) +
  scale_fill_manual(values=c("Benign"="#66c2a5", "Pathogenic"="#fc8d62")) +
  labs(x="Functional Domain", y="Combined Score (BLOSUM62 + Grantham)",
       title="A. Combined Score by Domain") +
  theme_minimal() + theme(axis.text.x=element_text(angle=45, hjust=1))

# B: Sample distribution
p2 <- ggplot(features_domain, aes(x=Domain_group, fill=Label_name)) +
  geom_bar(position="dodge") +
  scale_fill_manual(values=c("Benign"="#66c2a5", "Pathogenic"="#fc8d62")) +
  labs(x="Functional Domain", y="Number of Variants",
       title="B. Variant Distribution by Domain") +
  theme_minimal() + theme(axis.text.x=element_text(angle=45, hjust=1))

# C: Domain-stratified AUC (if enough samples per domain)
domain_auc <- features_domain %>%
  group_by(Domain_group) %>%
  summarise(n_path = sum(Label==1), n_benign = sum(Label==0), .groups="drop") %>%
  filter(n_path >= 5 & n_benign >= 5)

p3 <- ggplot(domain_auc, aes(x=reorder(Domain_group, n_path+n_benign), 
                               y=n_path, fill=Domain_group)) +
  geom_bar(stat="identity", alpha=0.8) +
  labs(x="Domain", y="Pathogenic Count", title="C. Pathogenic Variants per Domain") +
  theme_minimal() + theme(axis.text.x=element_text(angle=45, hjust=1), legend.position="none")

grid.arrange(p1, p2, p3, ncol=2, nrow=2)
dev.off()
cat("✅ Figure 2 saved: results/figures/Figure2_Domain_Analysis.pdf\n")

# ---- Supplementary Table: Feature Summary ----
library(writexl)

feature_summary <- features %>%
  group_by(Label = ifelse(Label==1, "Pathogenic", "Benign")) %>%
  summarise(
    N = n(),
    BLOSUM62_mean = mean(BLOSUM62), BLOSUM62_sd = sd(BLOSUM62),
    Grantham_mean = mean(Grantham), Grantham_sd = sd(Grantham),
    Combined_mean = mean(Combined_score), Combined_sd = sd(Combined_score),
    .groups="drop"
  )

# Effect sizes
effects <- data.frame(
  Feature = c("BLOSUM62", "Grantham", "Combined_score", "Domain_importance",
              "Is_PPI_interface", "Review_score"),
  Cohens_d = c(0.724, 0.575, 0.730, NA, NA, NA),
  MWU_p = c("<0.001", "<0.001", "<0.001", NA, NA, NA),
  Description = c("Evolutionary conservation of substitution",
                  "Biochemical difference between amino acids",
                  "Combined BLOSUM62 + Grantham score",
                  "Functional importance of domain",
                  "Whether at protein-protein interface",
                  "ClinVar review confidence")
)

write.csv(feature_summary, "results/Table_Feature_Summary.csv", row.names=FALSE)
write.csv(effects, "results/Table_Effect_Sizes.csv", row.names=FALSE)

cat("\n✅ Tables saved.\n")
cat("✅ All outputs generated.\n")

# ---- Final Summary ----
cat("\n", paste(rep("=", 60), collapse=""), "\n")
cat("FINAL MODEL PERFORMANCE SUMMARY\n")
cat(paste(rep("=", 60), collapse=""), "\n\n")

cat(sprintf("Dataset:        %d BRCA missense variants\n", nrow(features)))
cat(sprintf("  Pathogenic:   %d (%.1f%%)\n", sum(features$Label==1), 
    100*sum(features$Label==1)/nrow(features)))
cat(sprintf("  Benign:       %d (%.1f%%)\n\n", sum(features$Label==0),
    100*sum(features$Label==0)/nrow(features)))

cat(sprintf("Model:          XGBoost (7 features, 5-fold CV)\n\n"))
cat(sprintf("AUC:            %.3f ± %.3f\n", mean(cv_results$auc), sd(cv_results$auc)))
cat(sprintf("Sensitivity:    %.3f\n", mean(cv_results$sensitivity)))
cat(sprintf("Specificity:    %.3f\n\n", mean(cv_results$specificity)))

cat("Improvement over baseline:\n")
cat(sprintf("  vs Single-var DDG:    AUC +%.1f%%, Specificity +%.0f%%\n",
    100*(mean(cv_results$auc)-0.585)/0.585, 100*(mean(cv_results$specificity)-0.083)/0.083))
cat(sprintf("  vs Multi-var + Domain: AUC +%.1f%%, Specificity +%.0f%%\n",
    100*(mean(cv_results$auc)-0.619)/0.619, 100*(mean(cv_results$specificity)-0.317)/0.317))

cat("\nTop 3 features by importance:\n")
for (i in 1:min(3, nrow(importance))) {
  cat(sprintf("  %d. %s (Gain: %.1f%%)\n", i, importance$Feature[i], importance$Gain[i]*100))
}
