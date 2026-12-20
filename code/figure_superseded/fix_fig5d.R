## Fig5D→Fig5C v2: Annotation Gap — non-BRCA classified vs VUS
library(ggplot2)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4

.HALF_W <- 85 / 25.4
.BASE_FS <- 7
.CN_P <- "#C23531"; .CN_B <- "#3D6BA8"; .CN_GRAY <- "#5D6468"

df <- data.frame(
  Category = c("Classified\n(n=342)", "VUS\n(n=26,186)"),
  Count = c(342, 26186),
  stringsAsFactors = FALSE
)
df$Category <- factor(df$Category, levels = df$Category)

p <- ggplot(df, aes(x = Category, y = Count, fill = Category)) +
  geom_col(width = 0.5, alpha = 0.9) +
  geom_text(aes(label = format(Count, big.mark = ","), y = Count + 800),
            size = .BASE_FS / .pt, fontface = "bold") +
  scale_fill_manual(values = c(.CN_B, .CN_P)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15)),
                     labels = scales::comma) +
  annotate("text", x = 1.5, y = max(df$Count) * 0.5,
           label = "76:1", size = .BASE_FS * 1.2 / .pt,
           fontface = "bold", color = .CN_GRAY) +
  labs(x = "", y = "Number of Variants",
       title = "Annotation Gap (8 non-BRCA HRD Genes)",
       caption = "Only 1.3% of non-BRCA variants have definitive classification") +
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

cairo_pdf(file.path(out_dir, "Fig5C_AnnotationGap.pdf"),
          width = .HALF_W, height = mm2inch(60), family = "Arial")
print(p)
dev.off()

fi <- file.info(file.path(out_dir, "Fig5C_AnnotationGap.pdf"))
cat(sprintf("\nFig5C  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
