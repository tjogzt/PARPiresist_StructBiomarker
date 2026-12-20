## Fig1C v2: definite Pathogenic (46) vs Benign (72), 45x50mm, Arial
library(ggplot2)
library(ggsignif)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4
.W <- mm2inch(45); .H <- mm2inch(50); .FS <- 7.5

.sci_theme <- theme_minimal(base_size = .FS) + theme(
  axis.text = element_text(size = .FS, color = "black"),
  axis.title = element_text(size = .FS),
  plot.title = element_text(size = .FS + 1, face = "bold", hjust = 0.5),
  plot.margin = margin(6, 3, 1, 2, unit = "pt"),
  panel.grid.major = element_line(linewidth = 0.2),
  panel.grid.minor = element_blank(),
  axis.line = element_line(linewidth = 0.3, color = "black"),
  axis.ticks = element_line(linewidth = 0.3, color = "black"),
  legend.position = "none"
)

feat172 <- read.csv("data/processed/features_172_variants.csv")

# Use only DEFINITE Pathogenic (exclude "Likely Pathogenic")
feat172$Group <- ifelse(feat172$Original_Class == "Benign", "Benign",
                 ifelse(feat172$Original_Class == "Pathogenic", "Pathogenic", NA))
feat172 <- feat172[!is.na(feat172$Group), ]
feat172$DDG <- as.numeric(feat172$DDG_Precise)

cat(sprintf("Benign=%d, Pathogenic(definite)=%d\n",
  sum(feat172$Group=="Benign"), sum(feat172$Group=="Pathogenic")))

# Wilcoxon
wt <- wilcox.test(DDG ~ Group, data = feat172, exact = FALSE)
cat(sprintf("Wilcoxon p = %.4f\n", wt$p.value))

p <- ggplot(feat172, aes(x = Group, y = DDG, fill = Group)) +
  geom_violin(alpha = 0.7, linewidth = 0.3, draw_quantiles = 0.5) +
  geom_jitter(width = 0.12, alpha = 0.35, size = 0.8) +
  scale_fill_manual(values = c("Benign" = "#3D6BA8", "Pathogenic" = "#C23531")) +
  labs(title = expression(Delta*Delta*"G Distribution (172 variants)"),
       x = "", y = expression(Delta*Delta*"G (kcal/mol)")) +
  geom_signif(comparisons = list(c("Benign", "Pathogenic")),
              test = "wilcox.test", test.args = list(exact = FALSE),
              map_signif_level = c("***" = 0.001, "**" = 0.01, "*" = 0.05, "ns" = 1),
              textsize = .FS/.pt, tip_length = 0.01, vjust = 0.3,
              y_position = max(feat172$DDG, na.rm = TRUE) * 1.05) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.18))) +
  .sci_theme

cairo_pdf(file.path(out_dir, "Fig1C_DDG_Distribution.pdf"),
          width = .W, height = .H, family = "Arial")
print(p); dev.off()

fi <- file.info(file.path(out_dir, "Fig1C_DDG_Distribution.pdf"))
cat(sprintf("Fig1C  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
