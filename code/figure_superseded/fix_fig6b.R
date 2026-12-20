## Fig6B v2: VUS Domain — horizontal bar, Chinese palette
library(ggplot2)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4

.HALF_W <- 85 / 25.4
.BASE_FS <- 7
.CN_P <- "#C23531"

vus <- read.csv("results/vus_predictions_clean.csv")
vh <- vus[vus$Confidence == "High", ]

dc <- sort(table(vh$Domain), decreasing = TRUE)
dd <- data.frame(Domain = names(dc), Count = as.integer(dc))
dd <- dd[dd$Count >= 5, ]
dd <- dd[order(dd$Count, decreasing = TRUE), ]
dd$Domain <- factor(dd$Domain, levels = rev(dd$Domain))

n <- nrow(dd)
.cols <- colorRampPalette(c(.CN_P, "#E8927A"))(n)

cat(sprintf("Total high-confidence VUS: %d across %d domains\n", sum(dd$Count), n))
for (i in 1:n) {
  cat(sprintf("  %-12s %d\n", dd$Domain[i], dd$Count[i]))
}

p <- ggplot(dd, aes(x = Count, y = Domain)) +
  geom_col(aes(fill = Domain), width = 0.7, alpha = 0.9) +
  geom_text(aes(label = Count, x = Count + max(Count) * 0.03),
            size = .BASE_FS / .pt, hjust = 0) +
  scale_fill_manual(values = .cols) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(x = "High-Confidence VUS", y = "",
       title = paste0("VUS by Domain (n=", sum(dd$Count), " high-confidence)")) +
  theme_minimal(base_size = .BASE_FS) +
  theme(
    axis.text = element_text(size = .BASE_FS, color = "black"),
    axis.title.x = element_text(size = .BASE_FS),
    plot.title = element_text(size = .BASE_FS, face = "bold", hjust = 0.5),
    legend.position = "none",
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5, 30, 2, 2, unit = "pt"),
    axis.line = element_line(linewidth = 0.3, color = "black"),
    axis.ticks = element_line(linewidth = 0.3, color = "black")
  )

cairo_pdf(file.path(out_dir, "Fig6B_VUS_Domain.pdf"),
          width = .HALF_W, height = mm2inch(62), family = "Arial")
print(p)
dev.off()

fi <- file.info(file.path(out_dir, "Fig6B_VUS_Domain.pdf"))
cat(sprintf("\nFig6B  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
