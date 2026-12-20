## ============================================================
## Generate Supplementary Figures: S1C, S5A, S5B, S6A, S6B
## Uses cairo_pdf() + 7pt standard per SCI Figure Rules
## ============================================================
library(ggplot2)
library(dplyr)
library(pROC)
library(xgboost)

set.seed(49)
setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

.HALF_W  <- 85 / 25.4
.FULL_W  <- 180 / 25.4
.BASE_FS <- 7
.GENE_COL <- c("BRCA1"="#2c7bb6","BRCA2"="#fdae61","ATM"="#d7191c",
  "CHEK2"="#abd9e9","PALB2"="#fee090","BRIP1"="#a6d96a",
  "RAD51C"="#1b7837","RAD51D"="#762a83","BARD1"="#c51b7d","RAD51"="#666666")
.PB_COL <- c("Benign"="#66c2a5","Pathogenic"="#fc8d62")
mm2inch <- function(mm) mm / 25.4

# Load data
pangene <- read.csv("data/processed/features_pangene.csv")
for(col in c("BLOSUM62","Grantham","Combined_score","Domain_importance",
             "In_functional_domain","Is_PPI_interface","Review_score","Label")) {
  pangene[[col]] <- as.numeric(pangene[[col]])
}
pangene <- pangene[complete.cases(pangene[,c("BLOSUM62","Grantham",
  "Combined_score","Domain_importance","Label")]),]
pangene$Label_name <- ifelse(pangene$Label==1,"Pathogenic","Benign")

feature_cols <- c("BLOSUM62","Grantham","Combined_score","Domain_importance",
                   "In_functional_domain","Is_PPI_interface","Review_score")

# ================================================================
# FIGURE S1C: ClinVar Review Stars by Gene
# ================================================================
cat("=== Figure S1C: Review Stars by Gene ===\n")

pangene$Gene <- factor(pangene$Gene, 
  levels=names(sort(table(pangene$Gene), decreasing=TRUE)))
gene_counts_all <- table(pangene$Gene)
valid_genes <- names(gene_counts_all[gene_counts_all >= 10])
pangene_plot <- pangene[pangene$Gene %in% valid_genes,]

# Map review scores to labels
review_labels <- c("0"="No assertion","1"="Single submitter",
                   "2"="Multiple submitters","3"="Expert panel","4"="Practice guideline")
pangene_plot$Review_label <- review_labels[as.character(pangene_plot$Review_score)]

p_s1c <- ggplot(pangene_plot, aes(x=Gene, fill=Review_label)) +
  geom_bar(position="fill", width=0.7, color="white", linewidth=0.2) +
  scale_fill_manual(values=c("No assertion"="#cccccc",
    "Single submitter"="#abd9e9","Multiple submitters"="#2c7bb6",
    "Expert panel"="#1b7837","Practice guideline"="#d7191c")) +
  labs(x="Gene", y="Proportion", fill="ClinVar Review") +
  theme_minimal(base_size=.BASE_FS) +
  theme(
    axis.text.x=element_text(angle=45, hjust=1, size=.BASE_FS),
    axis.text.y=element_text(size=.BASE_FS),
    axis.title=element_text(size=.BASE_FS),
    legend.position="bottom",
    legend.text=element_text(size=.BASE_FS),
    legend.title=element_text(size=.BASE_FS, face="bold"),
    legend.key.size=unit(3,"mm"),
    plot.margin=margin(5,5,5,5,unit="pt"),
    axis.line=element_line(linewidth=0.3),
    axis.ticks=element_line(linewidth=0.3),
    panel.grid.major=element_line(linewidth=0.2),
    panel.grid.minor=element_blank()
  ) +
  guides(fill=guide_legend(nrow=2))

cairo_pdf(file.path(out_dir,"FigS1C_ReviewStars.pdf"),
          width=.FULL_W, height=mm2inch(85))
print(p_s1c)
dev.off()
cat("  Done: FigS1C_ReviewStars.pdf\n")

# ================================================================
# FIGURE S5A: ATM ROC Curve (per-gene model)
# ================================================================
cat("=== Figure S5A: ATM ROC ===\n")

atm_data <- pangene[pangene$Gene=="ATM",]
X_atm <- as.matrix(atm_data[, feature_cols])
y_atm <- atm_data$Label

set.seed(49)
# 5-fold CV for ATM
n_atm <- nrow(atm_data)
folds <- sample(rep(1:5, length.out=n_atm))
atm_preds <- numeric(n_atm)
for(k in 1:5) {
  train_idx <- which(folds != k)
  test_idx <- which(folds == k)
  dtrain <- xgb.DMatrix(X_atm[train_idx,], label=y_atm[train_idx])
  dtest <- xgb.DMatrix(X_atm[test_idx,], label=y_atm[test_idx])
  m <- xgb.train(list(objective="binary:logistic",max_depth=3,eta=0.05,
    subsample=0.8,colsample_bytree=0.8,nthread=2), dtrain, nrounds=80, verbose=0)
  atm_preds[test_idx] <- predict(m, dtest)
}
roc_atm <- roc(y_atm, atm_preds, quiet=TRUE)
cat(sprintf("  ATM ROC AUC: %.3f (n=%d)\n", auc(roc_atm), n_atm))

cairo_pdf(file.path(out_dir,"FigS5A_ATM_ROC.pdf"),
          width=.HALF_W, height=.HALF_W*1.1)

par(mar=c(3.5,3.5,2.5,1), mgp=c(2,0.5,0),
    cex=0.7, cex.axis=0.7, cex.lab=0.7, cex.main=0.75)

plot.roc(roc_atm, col="#d7191c", lwd=2, legacy.axes=TRUE,
         main=sprintf("ATM: XGBoost ROC (n=%d)", n_atm))
abline(a=0, b=1, lty=3, col="gray60", lwd=0.5)
legend("bottomright",
       legend=sprintf("ATM 5-fold CV AUC=%.3f", auc(roc_atm)),
       col="#d7191c", lwd=2, cex=0.55, bty="n")

dev.off()
cat("  Done: FigS5A_ATM_ROC.pdf\n")

# ================================================================
# FIGURE S5B: Pooled Non-BRCA ROC
# ================================================================
cat("=== Figure S5B: Pooled Non-BRCA ROC ===\n")

nonbrca_data <- pangene[!pangene$Gene %in% c("BRCA1","BRCA2"),]
X_nb <- as.matrix(nonbrca_data[, feature_cols])
y_nb <- nonbrca_data$Label

set.seed(49)
n_nb <- nrow(nonbrca_data)
folds <- sample(rep(1:5, length.out=n_nb))
nb_preds <- numeric(n_nb)
for(k in 1:5) {
  train_idx <- which(folds != k)
  test_idx <- which(folds == k)
  dtrain <- xgb.DMatrix(X_nb[train_idx,], label=y_nb[train_idx])
  dtest <- xgb.DMatrix(X_nb[test_idx,], label=y_nb[test_idx])
  m <- xgb.train(list(objective="binary:logistic",max_depth=4,eta=0.05,
    subsample=0.8,colsample_bytree=0.8,nthread=2), dtrain, nrounds=100, verbose=0)
  nb_preds[test_idx] <- predict(m, dtest)
}
roc_nb <- roc(y_nb, nb_preds, quiet=TRUE)
cat(sprintf("  Pooled non-BRCA ROC AUC: %.3f (n=%d)\n", auc(roc_nb), n_nb))

cairo_pdf(file.path(out_dir,"FigS5B_PooledNonBRCA_ROC.pdf"),
          width=.HALF_W, height=.HALF_W*1.1)

par(mar=c(3.5,3.5,2.5,1), mgp=c(2,0.5,0),
    cex=0.7, cex.axis=0.7, cex.lab=0.7, cex.main=0.75)

plot.roc(roc_nb, col="#1b7837", lwd=2, legacy.axes=TRUE,
         main=sprintf("Pooled Non-BRCA: XGBoost ROC (n=%d)", n_nb))
abline(a=0, b=1, lty=3, col="gray60", lwd=0.5)
legend("bottomright",
       legend=sprintf("8 non-BRCA genes, 5-fold CV AUC=%.3f", auc(roc_nb)),
       col="#1b7837", lwd=2, cex=0.55, bty="n")

dev.off()
cat("  Done: FigS5B_PooledNonBRCA_ROC.pdf\n")

# ================================================================
# FIGURE S6A & S6B: Top VUS Prediction Tables
# ================================================================
cat("=== Figure S6A/S6B: VUS Prediction Tables ===\n")

vus <- read.csv("results/vus_predictions_clean.csv")
cat(sprintf("  Loaded VUS: %d predictions\n", nrow(vus)))

# Sort by probability
vus_sorted <- vus[order(vus$pred_prob, decreasing=TRUE), ]

# Top 25 predicted pathogenic
top25_path <- head(vus_sorted, 25)
top25_benign <- tail(vus_sorted, 25)
top25_benign <- top25_benign[order(top25_benign$pred_prob), ]

# Helper: format table as PDF via grid
library(grid)

make_vus_table_pdf <- function(data, outpath, title, width_in, height_in) {
  cairo_pdf(outpath, width=width_in, height=height_in)
  
  # Prepare display columns
  display_cols <- c("Gene","HGVS_protein","BLOSUM62","Grantham","pred_prob","ClinVar_significance")
  # Try to find actual column names
  avail_cols <- intersect(display_cols, colnames(data))
  if(length(avail_cols)==0) avail_cols <- colnames(data)[1:min(6, ncol(data))]
  
  tab_data <- data[, avail_cols, drop=FALSE]
  
  grid.newpage()
  # Title
  grid.text(title, x=0.5, y=0.97, gp=gpar(fontsize=8, fontface="bold"))
  
  # Build table grob
  n_rows <- nrow(tab_data)
  n_cols <- ncol(tab_data)
  
  # Column headers
  col_w <- 1/n_cols
  for(j in seq_len(n_cols)) {
    grid.text(colnames(tab_data)[j], 
              x=(j-0.5)*col_w, y=0.93, 
              gp=gpar(fontsize=6, fontface="bold"))
  }
  
  # Data rows
  for(i in seq_len(min(n_rows, 25))) {
    y_pos <- 0.93 - i * 0.035
    for(j in seq_len(n_cols)) {
      val <- as.character(tab_data[i, j])
      if(nchar(val) > 15) val <- paste0(substr(val,1,14),"...")
      grid.text(val, x=(j-0.5)*col_w, y=y_pos, 
                gp=gpar(fontsize=5.5))
    }
    # Row separator
    if(i < n_rows) {
      grid.lines(x=c(0.02,0.98), y=y_pos-0.017, 
                 gp=gpar(col="gray85", lwd=0.3))
    }
  }
  
  dev.off()
  cat(sprintf("  Done: %s (%d rows)\n", basename(outpath), n_rows))
}

# S6A: Top 25 Pathogenic
make_vus_table_pdf(top25_path, 
  file.path(out_dir,"FigS6A_Top25_PathogenicVUS.pdf"),
  "Top 25 Predicted Pathogenic VUS", 
  .FULL_W, .FULL_W*1.3)

# S6B: Top 25 Benign
make_vus_table_pdf(top25_benign,
  file.path(out_dir,"FigS6B_Top25_BenignVUS.pdf"),
  "Top 25 Predicted Benign VUS",
  .FULL_W, .FULL_W*1.3)

# ================================================================
# VERIFICATION
# ================================================================
cat("\n========================================\n")
cat("=== SUPPLEMENTARY VERIFICATION ===\n")
cat("========================================\n")

out_files <- list.files(out_dir, pattern="\\.pdf$", full.names=TRUE)
for(f in sort(out_files)) {
  finfo <- file.info(f)
  cat(sprintf("  %-50s  %6.1f KB\n", basename(f), finfo$size/1024))
}
cat(sprintf("\nTotal: %d PDFs in %s/\n", length(out_files), out_dir))
cat("=== DONE ===\n")
