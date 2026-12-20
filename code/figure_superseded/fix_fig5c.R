## Fig5C v2: GDSC2 IC50 Boxplot — μM, ns annotation, Chinese palette
library(ggplot2)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4

.HALF_W <- 85 / 25.4
.BASE_FS <- 7
.CN_P <- "#C23531"; .CN_B <- "#3D6BA8"

gdsc <- read.csv("data/gdsc_download/GDSC2_Olaparic_final_BRCA_status.csv")
gdsc$Status <- ifelse(gdsc$BRCA_status == "Wild_type", "WT (n=932)", "BRCA-mut (n=35)")

# p-value from manuscript: Mann-Whitney p = 0.46
wt <- wilcox.test(IC50_uM ~ Status, data = gdsc, exact = FALSE)
pval <- wt$p.value

cat(sprintf("BRCA-mut median IC50: %.1f uM\n",
  median(gdsc$IC50_uM[gdsc$Status == "BRCA-mut (n=35)"])))
cat(sprintf("WT median IC50: %.1f uM\n",
  median(gdsc$IC50_uM[gdsc$Status == "WT (n=932)"])))
cat(sprintf("Mann-Whitney p = %.3f\n", pval))

ymax <- max(gdsc$IC50_uM, na.rm = TRUE)

p <- ggplot(gdsc, aes(x = Status, y = IC50_uM, fill = Status)) +
  geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3,
               width = 0.5, linewidth = 0.3) +
  scale_fill_manual(values = c("BRCA-mut (n=35)" = .CN_P, "WT (n=932)" = .CN_B)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.18))) +
  annotate("text", x = 1.5, y = ymax * 1.08,
           label = "ns", size = .BASE_FS / .pt, fontface = "bold") +
  annotate("segment", x = 1, xend = 2, y = ymax * 1.03, yend = ymax * 1.03,
           linewidth = 0.3) +
  labs(x = "", y = expression("Olaparib IC"[50]*" ("*mu*"M)"),
       title = "GDSC2: BRCA Status vs Olaparib",
       caption = "All 35 BRCA-mut lines carry truncating mutations only (zero missense)") +
  theme_minimal(base_size = .BASE_FS) +
  theme(
    axis.text = element_text(size = .BASE_FS, color = "black"),
    axis.title.y = element_text(size = .BASE_FS),
    plot.title = element_text(size = .BASE_FS, face = "bold", hjust = 0.5),
    plot.caption = element_text(size = .BASE_FS, hjust = 0.5, color = "gray40"),
    legend.position = "none",
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5, 5, 5, 5, unit = "pt"),
    axis.line = element_line(linewidth = 0.3, color = "black"),
    axis.ticks = element_line(linewidth = 0.3, color = "black")
  )

cairo_pdf(file.path(out_dir, "Fig5B_IC50_Boxplot.pdf"),
          width = .HALF_W, height = mm2inch(58), family = "Arial")
print(p)
dev.off()

fi <- file.info(file.path(out_dir, "Fig5B_IC50_Boxplot.pdf"))
cat(sprintf("\nFig5B  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
