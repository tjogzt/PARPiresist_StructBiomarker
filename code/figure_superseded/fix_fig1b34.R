## Fig1B3 + Fig1B4: 45x50mm, Arial, Chinese palette
library(ggplot2); library(dplyr)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4
.W <- mm2inch(45); .H <- mm2inch(50); .FS <- 7.5

.COL <- list(
  REVIEW = c("No assertion"="#D5D0C8","Single"="#DFC982","Multiple"="#4B87B5","Expert"="#509066"),
  DOMAIN = c("Other (0)"="#D5D0C8","BRC/BRCT (1)"="#4B87B5","RING (2)"="#D4933F","DBD (3)"="#C23531")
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
for (col in c("Review_score","Domain_importance","Label"))
  pangene[[col]] <- as.numeric(pangene[[col]])
pangene <- pangene[complete.cases(pangene[, c("Label")]), ]
brca <- pangene[pangene$Gene %in% c("BRCA1","BRCA2"), ]

# ================================================================
# Fig1B3: ClinVar Review Confidence
# ================================================================
cat("=== Fig1B3 ===\n")
review_labels <- c("0"="No assertion","1"="Single","2"="Multiple","3"="Expert")
rd <- table(factor(review_labels[as.character(pangene$Review_score)],
  levels = c("No assertion","Single","Multiple","Expert")))
rd_df <- data.frame(Level = names(rd), Count = as.numeric(rd))
rd_df$Level <- factor(rd_df$Level, levels = names(rd))

p3 <- ggplot(rd_df, aes(x = Level, y = Count, fill = Level)) +
  geom_bar(stat = "identity", width = 0.65) +
  geom_text(aes(label = Count), vjust = -0.3, size = .FS/.pt, fontface = "bold") +
  scale_fill_manual(values = .COL$REVIEW) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "ClinVar Review", y = "Variants", x = "") +
  .sci_theme + theme(axis.text.x = element_text(angle = 30, hjust = 1))

cairo_pdf(file.path(out_dir, "Fig1B3_ClinVar_Review.pdf"),
          width = .W, height = .H, family = "Arial")
print(p3); dev.off()
cat("  OK\n")

# ================================================================
# Fig1B4: Domain Importance (BRCA)
# ================================================================
cat("=== Fig1B4 ===\n")
domain_labels <- c("0"="Other (0)","1"="BRC/BRCT (1)","2"="RING (2)","3"="DBD (3)")
bd <- table(factor(domain_labels[as.character(brca$Domain_importance)],
  levels = c("Other (0)","BRC/BRCT (1)","RING (2)","DBD (3)")))
bd_df <- data.frame(Domain = names(bd), Count = as.numeric(bd))
bd_df$Domain <- factor(bd_df$Domain, levels = names(bd))

p4 <- ggplot(bd_df, aes(x = Domain, y = Count, fill = Domain)) +
  geom_bar(stat = "identity", width = 0.65) +
  geom_text(aes(label = Count), vjust = -0.3, size = .FS/.pt, fontface = "bold") +
  scale_fill_manual(values = .COL$DOMAIN) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "Domain Importance (BRCA)", y = "Variants", x = "") +
  .sci_theme + theme(axis.text.x = element_text(angle = 30, hjust = 1))

cairo_pdf(file.path(out_dir, "Fig1B4_Domain_Importance.pdf"),
          width = .W, height = .H, family = "Arial")
print(p4); dev.off()
cat("  OK\n")

for (f in c("Fig1B3_ClinVar_Review.pdf","Fig1B4_Domain_Importance.pdf")) {
  fi <- file.info(file.path(out_dir, f))
  cat(sprintf("  %-45s %5.1f KB\n", f, fi$size/1024))
}
