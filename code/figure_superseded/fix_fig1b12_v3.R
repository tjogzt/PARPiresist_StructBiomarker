## Fig1B1 + Fig1B2: 90x50mm, all x-axis labels visible, 45° if needed
library(ggplot2); library(dplyr)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4
.W <- mm2inch(90); .H <- mm2inch(50); .FS <- 7.5

.COL <- list(
  GENE = c("BRCA1"="#C03B4A","BRCA2"="#D4933F","ATM"="#D9553C",
    "CHEK2"="#B5A050","PALB2"="#60915A","BRIP1"="#3D7A8F",
    "RAD51C"="#3D6BA8","RAD51D"="#6B507A","BARD1"="#B0849E","RAD51"="#5D6468"),
  P = "#C23531", B = "#3D6BA8"
)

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
pangene$Label <- as.numeric(pangene$Label)
pangene <- pangene[complete.cases(pangene[, "Label"]), ]
pangene$Gene <- factor(pangene$Gene,
  levels = names(sort(table(pangene$Gene), decreasing = TRUE)))

# ================================================================
# Fig1B1: Variants per Gene (ggplot barplot, 45° labels)
# ================================================================
cat("=== Fig1B1 ===\n")
gc_df <- as.data.frame(sort(table(pangene$Gene), decreasing = TRUE))
colnames(gc_df) <- c("Gene", "Count")
gc_df$Gene <- factor(gc_df$Gene, levels = gc_df$Gene)

p1 <- ggplot(gc_df, aes(x = Gene, y = Count, fill = Gene)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = Count), vjust = -0.3, size = .FS / .pt, fontface = "bold") +
  scale_fill_manual(values = .COL$GENE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(title = "Variants per Gene (n=986)", y = "Number of Variants", x = "") +
  .sci_theme + theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

cairo_pdf(file.path(out_dir, "Fig1B1_Variants_per_Gene.pdf"),
          width = .W, height = .H, family = "Arial")
print(p1); dev.off()
cat("  OK\n")

# ================================================================
# Fig1B2: Pathogenic vs Benign (stacked or dodged? Let's use dodged)
# ================================================================
cat("=== Fig1B2 ===\n")
pangene$Label_name <- ifelse(pangene$Label == 1, "Pathogenic", "Benign")
gpb <- pangene %>%
  filter(Gene %in% names(which(table(Gene) >= 10))) %>%
  count(Gene, Label_name)

p2 <- ggplot(gpb, aes(x = Gene, y = n, fill = Label_name)) +
  geom_bar(stat = "identity", position = position_dodge(0.8), width = 0.7) +
  scale_fill_manual(values = c("Benign" = .COL$B, "Pathogenic" = .COL$P)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(title = "Pathogenic vs Benign by Gene", y = "Number of Variants", x = "") +
  .sci_theme + theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    legend.position = c(0.88, 0.88),
    legend.title = element_blank(),
    legend.text = element_text(size = .FS - 0.5),
    legend.key.size = unit(2.5, "mm"),
    legend.background = element_rect(fill = alpha("white", 0.7), color = NA))

cairo_pdf(file.path(out_dir, "Fig1B2_Pathogenic_vs_Benign.pdf"),
          width = .W, height = .H, family = "Arial")
print(p2); dev.off()
cat("  OK\n")

for (f in c("Fig1B1_Variants_per_Gene.pdf", "Fig1B2_Pathogenic_vs_Benign.pdf")) {
  fi <- file.info(file.path(out_dir, f))
  cat(sprintf("  %-45s %5.1f KB\n", f, fi$size/1024))
}
