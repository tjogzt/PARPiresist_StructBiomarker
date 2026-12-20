## Fig1B3 fixed: only 3★ and 4★ (actual data)
library(ggplot2)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4
.W <- mm2inch(45); .H <- mm2inch(50); .FS <- 7.5

.sci_theme <- theme_minimal(base_size = .FS) + theme(
  axis.text = element_text(size = .FS, color = "black"),
  axis.title = element_text(size = .FS),
  plot.title = element_text(size = .FS + 1, face = "bold", hjust = 0.5),
  plot.margin = margin(2, 2, 2, 2, unit = "pt"),
  panel.grid.major.x = element_blank(),
  panel.grid.minor = element_blank(),
  axis.line = element_line(linewidth = 0.3, color = "black"),
  axis.ticks = element_line(linewidth = 0.3, color = "black"),
  legend.position = "none"
)

pangene <- read.csv("data/processed/features_pangene.csv")
pangene$Review_score <- as.numeric(pangene$Review_score)
pangene <- pangene[complete.cases(pangene[, "Review_score"]), ]

# Map actual values to labels
pangene$Review_label <- ifelse(pangene$Review_score == 4,
  "Practice Guideline\n(4-star)", "Expert Panel\n(3-star)")
rd <- table(pangene$Review_label)
rd_df <- data.frame(Level = names(rd), Count = as.numeric(rd))
rd_df$Level <- factor(rd_df$Level, levels = c("Expert Panel\n(3-star)", "Practice Guideline\n(4-star)"))

p <- ggplot(rd_df, aes(x = Level, y = Count, fill = Level)) +
  geom_bar(stat = "identity", width = 0.5) +
  geom_text(aes(label = Count), vjust = -0.3, size = .FS/.pt, fontface = "bold") +
  scale_fill_manual(values = c("Expert Panel\n(3-star)" = "#509066", "Practice Guideline\n(4-star)" = "#C23531")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "ClinVar Review", y = "Variants", x = "") +
  .sci_theme + theme(axis.text.x = element_text(size = .FS - 0.5, angle = 45, hjust = 1))

cairo_pdf(file.path(out_dir, "Fig1B3_ClinVar_Review.pdf"),
          width = .W, height = .H, family = "Arial")
print(p); dev.off()
cat(sprintf("Fig1B3: Expert=%d, Guideline=%d\n", rd["Expert Panel (3-star)"], rd["Practice Guideline (4-star)"]))
