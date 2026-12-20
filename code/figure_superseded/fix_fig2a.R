## Fig2A v5: BLOSUM62 Distribution — X-AXIS MAPPING FIX
## Fix: geom_text uses Gene (factor), segment uses annotate() with numeric x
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

gene_class_counts <- table(pangene_plot$Gene, pangene_plot$Label_name)
gene_status <- data.frame(
  Gene = rownames(gene_class_counts),
  P = as.integer(gene_class_counts[, "Pathogenic"]),
  B = as.integer(gene_class_counts[, "Benign"]),
  box_ok = gene_class_counts[, "Pathogenic"] >= .MIN_PER_CLASS &
           gene_class_counts[, "Benign"] >= .MIN_PER_CLASS
)
box_genes   <- gene_status$Gene[gene_status$box_ok]

# ── P-values ────────────────────────────────────────────────────
gene_pvals <- list()
for (g in levels(pangene_plot$Gene)) {
  sub <- pangene_plot[pangene_plot$Gene == g, ]
  p_ct <- sum(sub$Label_name == "Pathogenic")
  b_ct <- sum(sub$Label_name == "Benign")
  if (p_ct >= 3 && b_ct >= 3) {
    wt <- wilcox.test(BLOSUM62 ~ Label_name, data = sub, exact = FALSE)
    star <- ifelse(wt$p.value < 0.001, "***",
            ifelse(wt$p.value < 0.01,  "**",
            ifelse(wt$p.value < 0.05,  "*",  "ns")))
    gene_pvals[[g]] <- list(p = wt$p.value, star = star)
  } else {
    gene_pvals[[g]] <- list(p = NA, star = "")
  }
}

# ── Annotation data (for geom_text, uses Gene column) ────────────
gene_levels <- levels(pangene_plot$Gene)
annot_text <- data.frame(
  Gene = character(), y_text = numeric(), label = character(),
  stringsAsFactors = FALSE)
annot_seg  <- data.frame(
  x = numeric(), xend = numeric(), y = numeric(), yend = numeric(),
  stringsAsFactors = FALSE)

for (i in seq_along(gene_levels)) {
  g <- gene_levels[i]
  star <- gene_pvals[[g]]$star
  pv   <- gene_pvals[[g]]$p
  if (!is.na(pv) && star != "") {
    sub <- pangene_plot[pangene_plot$Gene == g, ]
    ymax <- max(sub$BLOSUM62, na.rm = TRUE)
    yt <- ymax + 0.5
    yl <- ymax + 0.2
    
    annot_text <- rbind(annot_text, data.frame(
      Gene = g, y_text = yt, label = star, stringsAsFactors = FALSE))
    annot_seg <- rbind(annot_seg, data.frame(
      x = i - 0.25, xend = i + 0.25, y = yl, yend = yl,
      stringsAsFactors = FALSE))
  }
}

# Stagger overlapping y positions (same y → bump later rows up)
if (nrow(annot_text) > 1) {
  for (r in 2:nrow(annot_text)) {
    if (abs(annot_text$y_text[r] - annot_text$y_text[r-1]) < 0.3) {
      annot_text$y_text[r] <- annot_text$y_text[r-1] + 0.5
      annot_seg$y[r]      <- annot_text$y_text[r] - 0.3
      annot_seg$yend[r]   <- annot_text$y_text[r] - 0.3
    }
  }
}

cat("Annotations to place:\n")
for (r in 1:nrow(annot_text)) {
  cat(sprintf("  %-7s x=%.1f y=%.1f '%s'\n",
    annot_text$Gene[r], annot_seg$x[r]+0.25, annot_text$y_text[r], annot_text$label[r]))
}

# ── Build plot ──────────────────────────────────────────────────
p2a <- ggplot(pangene_plot, aes(x = Gene, y = BLOSUM62, fill = Label_name))

if (length(box_genes) > 0) {
  box_data <- pangene_plot[pangene_plot$Gene %in% box_genes, ]
  p2a <- p2a + geom_boxplot(
    data = box_data, outlier.shape = NA,
    width = 0.7, position = position_dodge(0.8),
    linewidth = 0.3, alpha = 0.7)
}

p2a <- p2a + geom_jitter(
  position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
  size = 0.6, alpha = 0.5)

p2a <- p2a +
  scale_fill_manual(values = .CN_COL) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.28))) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50",
             linewidth = 0.3) +
  labs(x = "Gene", y = "BLOSUM62 Score\n(negative = evolutionarily unfavorable)") +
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

# geom_text: uses Gene (factor) → correctly mapped to discrete x-axis
if (nrow(annot_text) > 0) {
  p2a <- p2a +
    geom_text(data = annot_text,
              aes(x = Gene, y = y_text, label = label),
              size = .BASE_FS / .pt, fontface = "bold",
              hjust = 0.5, vjust = 0, inherit.aes = FALSE)
}

# ── Save ────────────────────────────────────────────────────────
cairo_pdf(file.path(out_dir, "Fig2A_BLOSUM62_Distribution.pdf"),
          width = .FULL_W, height = mm2inch(85), family = "Arial")
print(p2a)
dev.off()

fi <- file.info(file.path(out_dir, "Fig2A_BLOSUM62_Distribution.pdf"))
cat(sprintf("\nFig2A  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
