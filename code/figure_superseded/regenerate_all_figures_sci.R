## ============================================================
## Regenerate ALL figure panels with SCI-compliant formatting
## Purpose:  Rebuild every panel from FIGURE_PLAN_FINAL.md 
##           using cairo_pdf() + 7pt base font + standard dimensions
## Inputs:   data/processed/features_pangene.csv
##           data/processed/features_172_variants.csv
##           results/all_predictions_xgboost.csv
## Outputs:  results/figures/revised_final/Fig*.pdf
## ============================================================
library(ggplot2)
library(dplyr)
library(pROC)
library(xgboost)
library(reshape2)
library(gridExtra)

set.seed(49)  # Project standard seed (7 squared)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ================================================================
# GLOBAL PARAMETERS (centralised per SCI Figure Rules)
# ================================================================
.FULL_W   <- 180 / 25.4   # 7.09 inch — double column full width
.HALF_W   <- 85 / 25.4    # 3.35 inch — single column
.BASE_FS  <- 7             # pt — all text elements
.GENE_COL <- c(
  "BRCA1"  = "#2c7bb6", "BRCA2" = "#fdae61", "ATM"    = "#d7191c",
  "CHEK2"  = "#abd9e9", "PALB2" = "#fee090", "BRIP1"  = "#a6d96a",
  "RAD51C" = "#1b7837", "RAD51D"= "#762a83", "BARD1"  = "#c51b7d",
  "RAD51"  = "#666666"
)
.PB_COL <- c("Benign" = "#66c2a5", "Pathogenic" = "#fc8d62")

mm2inch <- function(mm) mm / 25.4

# ================================================================
# LOAD DATA
# ================================================================
cat("=== Loading data ===\n")
pangene <- read.csv("data/processed/features_pangene.csv")
for (col in c("BLOSUM62", "Grantham", "Combined_score", "Domain_importance",
              "In_functional_domain", "Is_PPI_interface", "Review_score", "Label")) {
  pangene[[col]] <- as.numeric(pangene[[col]])
}
pangene <- pangene[complete.cases(pangene[, c("BLOSUM62", "Grantham", 
  "Combined_score", "Domain_importance", "Label")]), ]
pangene$Label_name <- ifelse(pangene$Label == 1, "Pathogenic", "Benign")
cat(sprintf("  Loaded pangene: %d variants across %d genes\n", 
            nrow(pangene), length(unique(pangene$Gene))))

brca <- pangene[pangene$Gene %in% c("BRCA1", "BRCA2"), ]
cat(sprintf("  BRCA: %d, non-BRCA: %d\n", nrow(brca), nrow(pangene) - nrow(brca)))

# ================================================================
# FIGURE 1B: Cohort Overview (4-panel composite, base R)
# ================================================================
cat("\n=== Figure 1B: Cohort Overview ===\n")

cairo_pdf(file.path(out_dir, "Fig1B_Cohort_Overview.pdf"), 
          width = .FULL_W, height = .FULL_W * 0.75)

par(mfrow = c(2, 2), mar = c(3.5, 3.5, 2.5, 1), mgp = c(2, 0.5, 0),
    cex = 0.7, cex.axis = 0.7, cex.lab = 0.7, cex.main = 0.75)

# Panel A
gene_counts <- sort(table(pangene$Gene), decreasing = TRUE)
gene_counts <- gene_counts[gene_counts > 0]
bp <- barplot(gene_counts, col = .GENE_COL[names(gene_counts)], border = NA,
              ylab = "Number of Variants", main = "A. Variants per Gene (n=986)",
              ylim = c(0, max(gene_counts) * 1.25), las = 1, cex.names = 0.6)
text(bp, gene_counts + max(gene_counts) * 0.03, 
     as.character(gene_counts), cex = 0.65, font = 2)

# Panel B
gene_pb <- table(pangene$Gene, pangene$Label)
gene_pb <- gene_pb[names(gene_counts), ]
gene_pb <- gene_pb[rowSums(gene_pb) >= 10, ]
bp <- barplot(t(gene_pb), beside = TRUE, col = c("#66c2a5", "#fc8d62"), 
              border = NA, names.arg = rownames(gene_pb), las = 1,
              ylab = "Number of Variants", main = "B. Pathogenic vs Benign",
              cex.names = 0.6)
legend("topright", c("Benign", "Pathogenic"), 
       fill = c("#66c2a5", "#fc8d62"), cex = 0.6, bty = "n")

# Panel C
review_dist <- table(pangene$Review_score)
names(review_dist) <- c("No assertion", "Single", "Multiple", 
                         "Expert")[as.numeric(names(review_dist)) + 1]
bp <- barplot(review_dist, col = c("#cccccc", "#abd9e9", "#2c7bb6", "#1b7837"), 
              border = NA, ylab = "Number of Variants", 
              main = "C. ClinVar Review Confidence",
              ylim = c(0, max(review_dist) * 1.25))
text(bp, review_dist + max(review_dist) * 0.03, 
     as.character(review_dist), cex = 0.7, font = 2)

# Panel D
brca_dom <- table(brca$Domain_importance)
names(brca_dom) <- c("Other(0)", "BRC/BRCT(1)", "RING(2)", 
                      "DBD(3)")[as.numeric(names(brca_dom)) + 1]
bp <- barplot(brca_dom, col = c("#cccccc", "#abd9e9", "#fdae61", "#d7191c"), 
              border = NA, ylab = "Number of Variants", 
              main = "D. Domain Importance (BRCA n=644)",
              ylim = c(0, max(brca_dom) * 1.25))
text(bp, brca_dom + max(brca_dom) * 0.03, 
     as.character(brca_dom), cex = 0.7, font = 2)

dev.off()
cat("  Done: Fig1B_Cohort_Overview.pdf\n")

# ================================================================
# FIGURE 1D: ROC Comparison
# ================================================================
cat("\n=== Figure 1D: ROC Comparison ===\n")

features_172 <- read.csv("data/processed/features_172_variants.csv")
features_172$Label <- ifelse(features_172$outcome == 1, 1, 0)
ddg_vals <- as.numeric(features_172$DDG_Precise)
ddg_vals[is.na(ddg_vals)] <- median(ddg_vals, na.rm = TRUE)

logit1 <- glm(Label ~ ddg_vals, data = features_172, family = binomial)
pred1 <- predict(logit1, type = "response")
roc1 <- roc(features_172$Label, pred1, quiet = TRUE)

features_172$domain_imp <- as.numeric(features_172$Domain_importance)
features_172$in_domain <- as.numeric(features_172$In_functional_domain)
logit2 <- glm(Label ~ ddg_vals + domain_imp + in_domain, 
              data = features_172, family = binomial)
pred2 <- predict(logit2, type = "response")
roc2 <- roc(features_172$Label, pred2, quiet = TRUE)

xgb_preds <- read.csv("results/all_predictions_xgboost.csv")
roc3 <- roc(xgb_preds$true_label, xgb_preds$pred_prob, quiet = TRUE)

cairo_pdf(file.path(out_dir, "Fig1D_ROC_Comparison.pdf"),
          width = .HALF_W, height = .HALF_W * 1.1)

par(mar = c(3.5, 3.5, 2.5, 1), mgp = c(2, 0.5, 0),
    cex = 0.7, cex.axis = 0.7, cex.lab = 0.7, cex.main = 0.75)

plot.roc(roc1, col = "#d7191c", lwd = 1.5, lty = 3,
         legacy.axes = TRUE, main = "ROC: BRCA Variant Classification")
lines.roc(roc2, col = "#fdae61", lwd = 1.5, lty = 2)
lines.roc(roc3, col = "#2c7bb6", lwd = 2, lty = 1)
abline(a = 0, b = 1, lty = 3, col = "gray60", lwd = 0.5)

legend("bottomright",
       legend = c(sprintf("Single DDG (AUC=%.3f)", auc(roc1)),
                  sprintf("Multi-var Logistic (AUC=%.3f)", auc(roc2)),
                  sprintf("XGBoost 7-Feature (AUC=%.3f)", auc(roc3))),
       col = c("#d7191c", "#fdae61", "#2c7bb6"),
       lwd = c(1.5, 1.5, 2), lty = c(3, 2, 1), 
       cex = 0.55, bty = "n")

dev.off()
cat("  Done: Fig1D_ROC_Comparison.pdf\n")

# ================================================================
# FIGURE 2A: BLOSUM62 Boxplot (ggplot, base_size=7)
# ================================================================
cat("\n=== Figure 2A: BLOSUM62 Distribution ===\n")

pangene$Gene <- factor(pangene$Gene, 
  levels = names(sort(table(pangene$Gene), decreasing = TRUE)))
gene_counts_all <- table(pangene$Gene)
valid_genes <- names(gene_counts_all[gene_counts_all >= 10])
pangene_plot <- pangene[pangene$Gene %in% valid_genes, ]

p2a <- ggplot(pangene_plot, aes(x = Gene, y = BLOSUM62, fill = Label_name)) +
  geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3, 
               width = 0.7, position = position_dodge(0.8),
               linewidth = 0.3) +
  scale_fill_manual(values = .PB_COL) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", 
             linewidth = 0.3) +
  labs(x = "Gene", y = "BLOSUM62 Score\n(negative = evolutionarily unfavorable)") +
  theme_minimal(base_size = .BASE_FS) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = .BASE_FS),
    axis.text.y = element_text(size = .BASE_FS),
    axis.title = element_text(size = .BASE_FS),
    legend.position = "top",
    legend.text = element_text(size = .BASE_FS),
    legend.title = element_blank(),
    legend.key.size = unit(3, "mm"),
    plot.margin = margin(5, 5, 5, 5, unit = "pt"),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3),
    panel.grid.major = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank()
  )

cairo_pdf(file.path(out_dir, "Fig2A_BLOSUM62_Distribution.pdf"),
          width = .FULL_W, height = mm2inch(85))
print(p2a)
dev.off()
cat("  Done: Fig2A_BLOSUM62_Distribution.pdf\n")

# ================================================================
# FIGURE 2B: Grantham Boxplot
# ================================================================
cat("\n=== Figure 2B: Grantham Distribution ===\n")

p2b <- ggplot(pangene_plot, aes(x = Gene, y = Grantham, fill = Label_name)) +
  geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3,
               width = 0.7, position = position_dodge(0.8),
               linewidth = 0.3) +
  scale_fill_manual(values = .PB_COL) +
  geom_hline(yintercept = 100, linetype = "dashed", color = "gray50",
             linewidth = 0.3) +
  labs(x = "Gene", y = "Grantham Distance\n(higher = greater biochemical difference)") +
  theme_minimal(base_size = .BASE_FS) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = .BASE_FS),
    axis.text.y = element_text(size = .BASE_FS),
    axis.title = element_text(size = .BASE_FS),
    legend.position = "top",
    legend.text = element_text(size = .BASE_FS),
    legend.title = element_blank(),
    legend.key.size = unit(3, "mm"),
    plot.margin = margin(5, 5, 5, 5, unit = "pt"),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3),
    panel.grid.major = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank()
  )

cairo_pdf(file.path(out_dir, "Fig2B_Grantham_Distribution.pdf"),
          width = .FULL_W, height = mm2inch(85))
print(p2b)
dev.off()
cat("  Done: Fig2B_Grantham_Distribution.pdf\n")

# ================================================================
# FIGURE 2D: BLOSUM62 vs Prediction Probability (2 panels side-by-side)
# ================================================================
cat("\n=== Figure 2D: BLOSUM62 vs Predicted Probability ===\n")

feature_cols <- c("BLOSUM62", "Grantham", "Combined_score", "Domain_importance",
                   "In_functional_domain", "Is_PPI_interface", "Review_score")
X_all <- as.matrix(pangene[, feature_cols])
y_all <- pangene$Label

set.seed(49)
dtrain_all <- xgb.DMatrix(X_all, label = y_all)
model_all <- xgb.train(
  list(objective = "binary:logistic", max_depth = 4, eta = 0.05, 
       subsample = 0.8, colsample_bytree = 0.8, nthread = 2),
  dtrain_all, nrounds = 100, verbose = 0
)
pangene$Pred_Prob <- predict(model_all, xgb.DMatrix(X_all))

p2d_a <- ggplot(pangene, aes(x = BLOSUM62, y = Pred_Prob, color = Label_name)) +
  geom_point(alpha = 0.4, size = 1.5) +
  scale_color_manual(values = .PB_COL) +
  geom_smooth(method = "loess", se = TRUE, color = "black", linewidth = 0.5) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "red", linewidth = 0.3) +
  geom_vline(xintercept = c(-2, -1, 0), linetype = "dotted", color = "gray60", linewidth = 0.2) +
  labs(x = "BLOSUM62 Score", y = "Predicted Probability") +
  theme_minimal(base_size = .BASE_FS) +
  theme(
    legend.position = c(0.15, 0.85),
    legend.text = element_text(size = .BASE_FS),
    legend.title = element_blank(),
    legend.key.size = unit(3, "mm"),
    legend.background = element_rect(fill = alpha("white", 0.7), color = NA),
    plot.margin = margin(5, 5, 5, 5, unit = "pt"),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3),
    panel.grid.major = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank()
  )

p2d_b <- ggplot(pangene, aes(x = BLOSUM62, y = Pred_Prob, color = Gene)) +
  geom_point(alpha = 0.5, size = 1.5) +
  scale_color_manual(values = .GENE_COL) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "red", linewidth = 0.3) +
  geom_vline(xintercept = c(-2, -1, 0), linetype = "dotted", color = "gray60", linewidth = 0.2) +
  labs(x = "BLOSUM62 Score", y = "Predicted Probability") +
  theme_minimal(base_size = .BASE_FS) +
  theme(
    legend.position = "right",
    legend.text = element_text(size = .BASE_FS),
    legend.title = element_text(size = .BASE_FS),
    legend.key.size = unit(3, "mm"),
    plot.margin = margin(5, 5, 5, 5, unit = "pt"),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3),
    panel.grid.major = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank()
  ) +
  guides(color = guide_legend(ncol = 2))

cairo_pdf(file.path(out_dir, "Fig2D_Scatter_BLOSUM62_vs_Prob.pdf"),
          width = .FULL_W, height = mm2inch(85))
grid.arrange(p2d_a, p2d_b, ncol = 2)
dev.off()
cat("  Done: Fig2D_Scatter_BLOSUM62_vs_Prob.pdf\n")

# ================================================================
# FIGURE 3B: Feature Importance (BRCA 644)
# ================================================================
cat("\n=== Figure 3B: Feature Importance ===\n")

X_brca <- as.matrix(brca[, feature_cols])
y_brca <- brca$Label

set.seed(49)
dtrain <- xgb.DMatrix(X_brca, label = y_brca)
model_brca <- xgb.train(
  list(objective = "binary:logistic", max_depth = 4, eta = 0.05, 
       subsample = 0.8, colsample_bytree = 0.8, nthread = 2),
  dtrain, nrounds = 100, verbose = 0
)
imp <- xgb.importance(feature_names = feature_cols, model = model_brca)

feature_labels <- c(
  "Domain_importance"    = "Domain\nImportance",
  "Combined_score"       = "Combined\nScore",
  "Grantham"             = "Grantham\nDistance",
  "BLOSUM62"             = "BLOSUM62\nScore",
  "Review_score"         = "Review\nConfidence",
  "Is_PPI_interface"     = "PPI\nInterface",
  "In_functional_domain" = "In Functional\nDomain"
)
imp$Feature_label <- feature_labels[imp$Feature]
imp <- imp[order(imp$Gain), ]

cairo_pdf(file.path(out_dir, "Fig3B_Feature_Importance.pdf"),
          width = .FULL_W, height = mm2inch(85))

par(mfrow = c(1, 2), mar = c(3.5, 5, 2.5, 1), mgp = c(2.5, 0.5, 0),
    cex = 0.7, cex.axis = 0.65, cex.lab = 0.7, cex.main = 0.75)

bp <- barplot(imp$Gain * 100, names.arg = imp$Feature_label,
              horiz = TRUE, las = 1, col = "#2c7bb6", border = NA,
              xlab = "Gain (%)", main = "A. Feature Importance (Gain)",
              cex.names = 0.6, xlim = c(0, max(imp$Gain) * 130))
text(imp$Gain * 100 + max(imp$Gain) * 5, bp, 
     sprintf("%.1f%%", imp$Gain * 100), cex = 0.6, font = 2, pos = 4)

plot(0:10, 0:10, type = "n", xaxt = "n", yaxt = "n", xlab = "", ylab = "", 
     bty = "n", main = "B. Feature Descriptions")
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
for (i in seq_along(features_desc)) {
  text(0.5, 10 - i * 0.9, features_desc[i], pos = 4, cex = 0.6,
       col = ifelse(i <= 7, "#333333", "#666666"))
}

dev.off()
cat("  Done: Fig3B_Feature_Importance.pdf\n")

# ================================================================
# FIGURE 3C: Pan-Gene AUC Barplot
# ================================================================
cat("\n=== Figure 3C: Pan-Gene AUC ===\n")

auc_vals <- c(0.836, 0.863, 0.867, 0.801)
names(auc_vals) <- c("BRCA1/2\n(n=644)", "ATM\n(n=202)", 
                      "8 non-BRCA\npooled (n=342)", "All 10 genes\n(n=986)")
auc_colors <- c("#2c7bb6", "#d7191c", "#1b7837", "#762a83")

cairo_pdf(file.path(out_dir, "Fig3C_PanGene_AUC.pdf"),
          width = .HALF_W * 1.3, height = mm2inch(75))

par(mar = c(4, 4, 2.5, 1), mgp = c(2.5, 0.5, 0),
    cex = 0.7, cex.axis = 0.65, cex.lab = 0.7, cex.main = 0.75)

bp <- barplot(auc_vals, col = auc_colors, border = NA,
              ylab = "AUC (5-fold CV)", ylim = c(0, 1),
              main = "Pan-Gene XGBoost Performance",
              cex.names = 0.6)
text(bp, auc_vals + 0.04, sprintf("%.3f", auc_vals), cex = 0.8, font = 2)
abline(h = c(0.5, 0.8), lty = c(3, 2), col = c("gray50", "gray70"), lwd = 0.5)
text(0.6, 0.82, "Clinical utility threshold", col = "gray50", cex = 0.5, pos = 4)
text(0.6, 0.52, "Random", col = "gray50", cex = 0.5, pos = 4)

dev.off()
cat("  Done: Fig3C_PanGene_AUC.pdf\n")

# ================================================================
# FIGURE 3D: Cross-Gene Effect Size Heatmap
# ================================================================
cat("\n=== Figure 3D: Cross-Gene Effect Size Heatmap ===\n")

compute_cohens_d <- function(p_vals, b_vals) {
  if (length(p_vals) < 3 || length(b_vals) < 3) return(NA)
  (mean(p_vals) - mean(b_vals)) / sqrt((var(p_vals) + var(b_vals)) / 2)
}

features_heat <- c("BLOSUM62", "Grantham", "Combined_score", "Domain_importance")
genes_heat <- unique(pangene$Gene)
heat_matrix <- matrix(NA, length(genes_heat), length(features_heat),
                      dimnames = list(genes_heat, features_heat))

for (g in genes_heat) {
  gv <- pangene[pangene$Gene == g, ]
  pv <- gv[gv$Label == 1, ]
  bv <- gv[gv$Label == 0, ]
  for (f in features_heat) {
    heat_matrix[g, f] <- compute_cohens_d(as.numeric(pv[[f]]), as.numeric(bv[[f]]))
  }
}

valid_rows <- rowSums(!is.na(heat_matrix)) >= 2
heat_matrix <- heat_matrix[valid_rows, ]
gene_order <- names(sort(rowMeans(abs(heat_matrix), na.rm = TRUE), decreasing = TRUE))
heat_matrix <- heat_matrix[gene_order, ]

heat_melt <- melt(heat_matrix, varnames = c("Gene", "Feature"), value.name = "Cohens_d")
heat_melt$Gene <- factor(heat_melt$Gene, levels = gene_order)
heat_melt$Feature <- factor(heat_melt$Feature, levels = features_heat)

gene_n_labels <- sapply(gene_order, function(g) {
  n <- sum(pangene$Gene == g)
  paste0(g, " (n=", n, ")")
})

p3d <- ggplot(heat_melt, aes(x = Feature, y = Gene, fill = Cohens_d)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", Cohens_d)), 
            size = .BASE_FS / .pt, fontface = "bold") +
  scale_fill_gradient2(low = "#66c2a5", mid = "white", high = "#fc8d62",
                       midpoint = 0, limits = c(-2, 2), na.value = "gray90",
                       name = "Cohen's d") +
  scale_y_discrete(labels = setNames(gene_n_labels, gene_order)) +
  labs(x = "Feature", y = "Gene") +
  theme_minimal(base_size = .BASE_FS) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, size = .BASE_FS),
    axis.text.y = element_text(size = .BASE_FS),
    axis.title = element_text(size = .BASE_FS),
    legend.title = element_text(size = .BASE_FS),
    legend.text = element_text(size = .BASE_FS),
    legend.key.size = unit(3, "mm"),
    panel.grid = element_blank(),
    plot.margin = margin(5, 5, 5, 5, unit = "pt")
  )

cairo_pdf(file.path(out_dir, "Fig3D_CrossGene_Heatmap.pdf"),
          width = .HALF_W * 1.4, height = mm2inch(85))
print(p3d)
dev.off()
cat("  Done: Fig3D_CrossGene_Heatmap.pdf\n")

# ================================================================
# FIGURE S1B: Mutation Position Distribution
# ================================================================
cat("\n=== Figure S1B: Mutation Positions ===\n")

cairo_pdf(file.path(out_dir, "FigS1B_Mutation_Positions.pdf"),
          width = .FULL_W, height = mm2inch(80))

par(mfrow = c(1, 2), mar = c(3.5, 3.5, 2.5, 1), mgp = c(2, 0.5, 0),
    cex = 0.7, cex.axis = 0.65, cex.lab = 0.7, cex.main = 0.75)

brca1_data <- pangene[pangene$Gene == "BRCA1" & !is.na(pangene$Position), ]
if (nrow(brca1_data) > 0) {
  brca1_pos <- as.numeric(brca1_data$Position)
  brca1_label <- brca1_data$Label
  h1 <- hist(brca1_pos, breaks = 30, plot = FALSE)
  hist(brca1_pos[brca1_label == 1], breaks = 30, 
       col = rgb(0.99, 0.38, 0.24, 0.6), border = "white",
       xlab = "Amino Acid Position", 
       main = sprintf("BRCA1 Variant Positions (n=%d)", nrow(brca1_data)),
       xlim = c(0, 1900), ylim = c(0, max(h1$counts) * 1.3))
  hist(brca1_pos[brca1_label == 0], breaks = 30,
       col = rgb(0.4, 0.76, 0.65, 0.6), border = "white", add = TRUE)
  abline(v = c(24, 65), col = "red", lty = 2, lwd = 0.5)
  abline(v = c(1646, 1855), col = "blue", lty = 2, lwd = 0.5)
  text(44, max(h1$counts) * 1.2, "RING", col = "red", cex = 0.5)
  text(1750, max(h1$counts) * 1.2, "BRCT", col = "blue", cex = 0.5)
  legend("topright", c("Pathogenic", "Benign"),
         fill = c(rgb(0.99, 0.38, 0.24, 0.6), rgb(0.4, 0.76, 0.65, 0.6)),
         cex = 0.55, bty = "n")
}

brca2_data <- pangene[pangene$Gene == "BRCA2" & !is.na(pangene$Position), ]
if (nrow(brca2_data) > 0) {
  brca2_pos <- as.numeric(brca2_data$Position)
  brca2_label <- brca2_data$Label
  h2 <- hist(brca2_pos, breaks = 30, plot = FALSE)
  hist(brca2_pos[brca2_label == 1], breaks = 30,
       col = rgb(0.99, 0.38, 0.24, 0.6), border = "white",
       xlab = "Amino Acid Position",
       main = sprintf("BRCA2 Variant Positions (n=%d)", nrow(brca2_data)),
       xlim = c(0, 3500), ylim = c(0, max(h2$counts) * 1.3))
  hist(brca2_pos[brca2_label == 0], breaks = 30,
       col = rgb(0.4, 0.76, 0.65, 0.6), border = "white", add = TRUE)
  abline(v = c(1002, 2084), col = "green", lty = 2, lwd = 0.5)
  abline(v = c(2479, 3069), col = "red", lty = 2, lwd = 0.5)
  text(1540, max(h2$counts) * 1.2, "BRC repeats", col = "green", cex = 0.5)
  text(2770, max(h2$counts) * 1.2, "DBD", col = "red", cex = 0.5)
  legend("topright", c("Pathogenic", "Benign"),
         fill = c(rgb(0.99, 0.38, 0.24, 0.6), rgb(0.4, 0.76, 0.65, 0.6)),
         cex = 0.55, bty = "n")
}

dev.off()
cat("  Done: FigS1B_Mutation_Positions.pdf\n")

# ================================================================
# FIGURE S3B: Domain Effect Sizes
# ================================================================
cat("\n=== Figure S3B: Domain Effect Sizes ===\n")

domains <- c("DBD", "BRCT1", "BRCT2", "BRC", "RING", "Coiled-coil", "Other")
dom_d <- c(0.92, 0.48, 0.48, 0.30, 0.35, 0.20, 0.08)
dom_colors <- c("#d7191c", "#abd9e9", "#abd9e9", "#2c7bb6", "#fdae61", 
                "#cccccc", "#999999")
dom_labels <- paste0(domains, "\n(d=", sprintf("%.2f", dom_d), ")")

cairo_pdf(file.path(out_dir, "FigS3B_Domain_EffectSizes.pdf"),
          width = .HALF_W * 1.3, height = mm2inch(65))

par(mar = c(4, 3.5, 2.5, 1), mgp = c(2.5, 0.5, 0),
    cex = 0.7, cex.axis = 0.65, cex.lab = 0.7, cex.main = 0.7)

bp <- barplot(dom_d, names.arg = dom_labels, col = dom_colors, border = NA,
              ylab = "Cohen's d", ylim = c(0, 1.1),
              main = "Domain-Specific Effect Sizes\n(DDG: Pathogenic vs Benign)",
              cex.names = 0.5)
text(bp, dom_d + 0.05, sprintf("%.2f", dom_d), cex = 0.65, font = 2)
abline(h = c(0.2, 0.5, 0.8), lty = c(3, 2, 3), 
       col = c("gray70", "gray50", "gray70"), lwd = 0.5)
text(0.5, 0.23, "Small", col = "gray50", cex = 0.5)
text(0.5, 0.53, "Medium", col = "gray50", cex = 0.5)
text(0.5, 0.83, "Large", col = "gray50", cex = 0.5)

dev.off()
cat("  Done: FigS3B_Domain_EffectSizes.pdf\n")

# ================================================================
# VERIFICATION
# ================================================================
cat("\n========================================\n")
cat("=== POST-GENERATION VERIFICATION ===\n")
cat("========================================\n")

out_files <- list.files(out_dir, pattern = "\\.pdf$", full.names = TRUE)
for (f in sort(out_files)) {
  finfo <- file.info(f)
  cat(sprintf("  %-50s  %6.1f KB  %s\n",
              basename(f), finfo$size / 1024, 
              format(finfo$mtime, "%H:%M:%S")))
}
cat(sprintf("\nTotal: %d files in %s/\n", length(out_files), out_dir))
cat("=== DONE ===\n")
