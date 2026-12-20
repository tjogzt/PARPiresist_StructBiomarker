## Fig2B v2: Grantham Distribution — same fixes as Fig2A
## (1) Per-class >= 5 for boxplot, else jitter only
## (2) Wilcoxon significance annotations per gene (text only, no brackets)
## Chinese palette: Benign=#3D6BA8, Pathogenic=#C23531
library(ggplot2)
library(dplyr)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4

.FULL_W  <- 180 / 25.4
.BASE_FS <- 7
.CN_COL  <- c("Benign" = "#3D6BA8", "Pathogenic" = "#C23531")
.MIN_PER_CLASS <- 5

set.seed(49)

# ── Load ────────────────────────────────────────────────────────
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
gene_counts <- table(pangene$Gene)
valid_genes <- names(gene_counts[gene_counts >= 10])
pangene_plot <- pangene[pangene$Gene %in% valid_genes, ]
pangene_plot$Gene <- droplevels(pangene_plot$Gene)

# ── Per-class status ────────────────────────────────────────────
gene_class_counts <- table(pangene_plot$Gene, pangene_plot$Label_name)
gene_status <- data.frame(
  Gene = rownames(gene_class_counts),
  P = as.integer(gene_class_counts[, "Pathogenic"]),
  B = as.integer(gene_class_counts[, "Benign"]),
  box_ok = gene_class_counts[, "Pathogenic"] >= .MIN_PER_CLASS &
           gene_class_counts[, "Benign"] >= .MIN_PER_CLASS
)
box_genes <- gene_status$Gene[gene_status$box_ok]

cat("Boxplot genes:", paste(box_genes, collapse=", "), "\n")

# ── Compute p-values ────────────────────────────────────────────
gene_pvals <- list()
for (g in levels(pangene_plot$Gene)) {
  sub <- pangene_plot[pangene_plot$Gene == g, ]
  p_ct <- sum(sub$Label_name == "Pathogenic")
  b_ct <- sum(sub$Label_name == "Benign")
  if (p_ct >= 3 && b_ct >= 3) {
    wt <- wilcox.test(Grantham ~ Label_name, data = sub, exact = FALSE)
    star <- ifelse(wt$p.value < 0.001, "***",
            ifelse(wt$p.value < 0.01,  "**",
            ifelse(wt$p.value < 0.05,  "*",  "ns")))
    gene_pvals[[g]] <- list(p = wt$p.value, star = star)
    cat(sprintf("%-7s P=%.2e  %s\n", g, wt$p.value, star))
  } else {
    gene_pvals[[g]] <- list(p = NA, star = "")
    cat(sprintf("%-7s P=%d B=%d  (insufficient)\n", g, p_ct, b_ct))
  }
}

# ── Annotation data frame ───────────────────────────────────────
gene_levels <- levels(pangene_plot$Gene)
annot_df <- data.frame(
  Gene = character(), y_text = numeric(), label = character(),
  stringsAsFactors = FALSE)

for (i in seq_along(gene_levels)) {
  g <- gene_levels[i]
  star <- gene_pvals[[g]]$star
  pv   <- gene_pvals[[g]]$p
  if (!is.na(pv) && star != "") {
    sub <- pangene_plot[pangene_plot$Gene == g, ]
    ymax <- max(sub$Grantham, na.rm = TRUE)
    annot_df <- rbind(annot_df, data.frame(
      Gene = g, y_text = ymax + 12, label = star,
      stringsAsFactors = FALSE))
  }
}

# Stagger overlapping y positions
if (nrow(annot_df) > 1) {
  for (r in 2:nrow(annot_df)) {
    if (abs(annot_df$y_text[r] - annot_df$y_text[r-1]) < 10) {
      annot_df$y_text[r] <- annot_df$y_text[r-1] + 20
    }
  }
}

cat("\nAnnotations:\n")
for (r in 1:nrow(annot_df)) {
  cat(sprintf("  %-7s y=%.0f '%s'\n", annot_df$Gene[r], annot_df$y_text[r], annot_df$label[r]))
}

# ── Build plot ──────────────────────────────────────────────────
p2b <- ggplot(pangene_plot, aes(x = Gene, y = Grantham, fill = Label_name))

if (length(box_genes) > 0) {
  box_data <- pangene_plot[pangene_plot$Gene %in% box_genes, ]
  p2b <- p2b + geom_boxplot(
    data = box_data, outlier.shape = NA,
    width = 0.7, position = position_dodge(0.8),
    linewidth = 0.3, alpha = 0.7)
}

p2b <- p2b + geom_jitter(
  position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
  size = 0.6, alpha = 0.5)

p2b <- p2b +
  scale_fill_manual(values = .CN_COL) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.28))) +
  geom_hline(yintercept = 100, linetype = "dashed", color = "gray50",
             linewidth = 0.3) +
  labs(x = "Gene", y = "Grantham Distance\n(higher = greater biochemical difference)") +
  coord_cartesian(clip = "off") +
  theme_minimal(base_size = .BASE_FS) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = .BASE_FS),
    axis.text.y = element_text(size = .BASE_FS),
    axis.title = element_text(size = .BASE_FS),
    legend.position = "top",
    legend.text = element_text(size = .BASE_FS),
    legend.title = element_blank(),
    legend.key.size = unit(3, "mm"),
    plot.margin = margin(5, 5, 10, 5, unit = "pt"),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3),
    panel.grid.major = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank()
  )

# ── Text annotations ────────────────────────────────────────────
if (nrow(annot_df) > 0) {
  p2b <- p2b +
    geom_text(data = annot_df,
              aes(x = Gene, y = y_text, label = label),
              size = .BASE_FS / .pt, fontface = "bold",
              hjust = 0.5, vjust = 0, inherit.aes = FALSE)
}

# ── Save ────────────────────────────────────────────────────────
cairo_pdf(file.path(out_dir, "Fig2B_Grantham_Distribution.pdf"),
          width = .FULL_W, height = mm2inch(85), family = "Arial")
print(p2b)
dev.off()

fi <- file.info(file.path(out_dir, "Fig2B_Grantham_Distribution.pdf"))
cat(sprintf("\nFig2B  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
