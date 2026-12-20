## Fig4B v2: Domain-level Effect Size — heatmap
library(ggplot2); library(reshape2)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4

.HALF_W <- 85 / 25.4 * 1.5
.BASE_FS <- 7
.CN_P <- "#C23531"; .CN_B <- "#3D6BA8"; .CN_WHITE <- "#F5F0E8"

# ── Data ────────────────────────────────────────────────────────
eff_df <- data.frame(
  Domain = c("DBD","BRCT1","BRCT2","BRC","Other"),
  BLOSUM62 = c(-0.90, -0.40, -0.22, -0.63, -0.54),
  Grantham = c(0.59, 0.37, 0.24, 0.45, 0.31),
  Combined = c(0.89, 0.41, 0.24, 0.63, 0.52)
)

eff_melt <- melt(eff_df, id.vars = "Domain", variable.name = "Feature", value.name = "Cohens_d")
eff_melt$Feature <- factor(eff_melt$Feature, levels = c("BLOSUM62","Grantham","Combined"))
eff_melt$Domain <- factor(eff_melt$Domain, levels = c("DBD","BRC","Other","BRCT1","BRCT2"))

cat("Domain-level Cohen d:\n")
for (i in 1:nrow(eff_melt)) {
  cat(sprintf("  %-8s %-10s d=%.2f\n", eff_melt$Domain[i], eff_melt$Feature[i], eff_melt$Cohens_d[i]))
}

# ── Plot ────────────────────────────────────────────────────────
p <- ggplot(eff_melt, aes(x = Domain, y = Feature, fill = Cohens_d)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", Cohens_d)),
            size = .BASE_FS / .pt, fontface = "bold") +
  scale_fill_gradient2(low = .CN_B, mid = .CN_WHITE, high = .CN_P,
    midpoint = 0, limits = c(-1, 1), name = "Cohen's d") +
  labs(x = "Functional Domain", y = "",
       title = "Feature Effect Size by Domain (BRCA)") +
  theme_minimal(base_size = .BASE_FS) +
  theme(
    axis.text = element_text(size = .BASE_FS, color = "black"),
    axis.title.x = element_text(size = .BASE_FS),
    plot.title = element_text(size = .BASE_FS, face = "bold", hjust = 0.5),
    legend.position = "right",
    legend.text = element_text(size = .BASE_FS),
    legend.title = element_text(size = .BASE_FS),
    legend.key.size = unit(4, "mm"),
    panel.grid = element_blank(),
    plot.margin = margin(5, 5, 2, 2, unit = "pt")
  )

cairo_pdf(file.path(out_dir, "Fig4B_EffectSize_Comparison.pdf"),
          width = .HALF_W, height = mm2inch(55), family = "Arial")
print(p)
dev.off()

fi <- file.info(file.path(out_dir, "Fig4B_EffectSize_Comparison.pdf"))
cat(sprintf("\nFig4B  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
