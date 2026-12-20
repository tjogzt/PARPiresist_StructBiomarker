## ============================================================
## Split Fig1B into 4 standalone panels
## Panel 1: Variants per Gene
## Panel 2: Pathogenic vs Benign per Gene
## Panel 3: ClinVar Review Confidence
## Panel 4: Domain Importance (BRCA)
## All: 90mm width, Arial 7pt+, cairo_pdf, Chinese palette
## ============================================================
# Arial is natively available on macOS via cairo_pdf(family="Arial")
setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Chinese palette
.COL <- list(
  GENE = c("BRCA1"="#C03B4A","BRCA2"="#D4933F","ATM"="#D9553C",
    "CHEK2"="#B5A050","PALB2"="#60915A","BRIP1"="#3D7A8F",
    "RAD51C"="#3D6BA8","RAD51D"="#6B507A","BARD1"="#B0849E","RAD51"="#5D6468"),
  P = "#C23531", B = "#3D6BA8",
  REVIEW = c("#D5D0C8","#DFC982","#4B87B5","#509066"),
  DOMAIN = c("Other(0)"="#D5D0C8","BRC/BRCT(1)"="#4B87B5","RING(2)"="#D4933F","DBD(3)"="#C23531")
)

mm2inch <- function(mm) mm / 25.4
.W  <- mm2inch(90)   # 90mm panel width
.BASE_FS <- 7.5       # slightly above 7pt for readability

pangene <- read.csv("data/processed/features_pangene.csv")
for (col in c("BLOSUM62","Grantham","Combined_score","Domain_importance",
              "In_functional_domain","Is_PPI_interface","Review_score","Label")) {
  pangene[[col]] <- as.numeric(pangene[[col]])
}
pangene <- pangene[complete.cases(pangene[, c("BLOSUM62","Grantham",
  "Combined_score","Domain_importance","Label")]), ]
brca <- pangene[pangene$Gene %in% c("BRCA1","BRCA2"), ]

# ================================================================
# Panel 1: Variants per Gene
# ================================================================
cat("=== Fig1B_1: Variants per Gene ===\n")
gc <- sort(table(pangene$Gene), decreasing = TRUE)
.H1 <- mm2inch(55)  # height for single barplot

cairo_pdf(file.path(out_dir, "Fig1B1_Variants_per_Gene.pdf"),
          width = .W, height = .H1, family = "Arial")
par(mar = c(4, 4, 2, 1), mgp = c(2.5, 0.5, 0), family = "Arial",
    cex = 0.75, cex.axis = 0.7, cex.lab = 0.75, cex.main = 0.8)
bp <- barplot(gc, col = .COL$GENE[names(gc)], border = NA,
  ylab = "Number of Variants",
  ylim = c(0, max(gc) * 1.2), las = 1, cex.names = 0.65)
text(bp, gc + max(gc) * 0.03, as.character(gc), cex = 0.7, font = 2)
dev.off()
cat("  OK\n")

# ================================================================
# Panel 2: Pathogenic vs Benign per Gene
# ================================================================
cat("=== Fig1B_2: Pathogenic vs Benign ===\n")
gpb <- table(pangene$Gene, pangene$Label)
gpb <- gpb[names(gc), ]
gpb <- gpb[rowSums(gpb) >= 10, ]

cairo_pdf(file.path(out_dir, "Fig1B2_Pathogenic_vs_Benign.pdf"),
          width = .W, height = .H1, family = "Arial")
par(mar = c(4, 4, 2, 1), mgp = c(2.5, 0.5, 0), family = "Arial",
    cex = 0.75, cex.axis = 0.7, cex.lab = 0.75, cex.main = 0.8)
bp <- barplot(t(gpb), beside = TRUE, col = c(.COL$B, .COL$P), border = NA,
  names.arg = rownames(gpb), las = 1,
  ylab = "Number of Variants", cex.names = 0.65)
legend("topright", c("Benign", "Pathogenic"),
  fill = c(.COL$B, .COL$P), cex = 0.65, bty = "n")
dev.off()
cat("  OK\n")

# ================================================================
# Panel 3: ClinVar Review Confidence
# ================================================================
cat("=== Fig1B_3: ClinVar Review ===\n")
rd <- table(pangene$Review_score)
names(rd) <- c("No assertion", "Single", "Multiple", "Expert")[as.numeric(names(rd)) + 1]

cairo_pdf(file.path(out_dir, "Fig1B3_ClinVar_Review.pdf"),
          width = .W, height = .H1, family = "Arial")
par(mar = c(4, 4, 2, 1), mgp = c(2.5, 0.5, 0), family = "Arial",
    cex = 0.75, cex.axis = 0.7, cex.lab = 0.75, cex.main = 0.8)
bp <- barplot(rd, col = .COL$REVIEW[names(rd)], border = NA,
  ylab = "Number of Variants",
  ylim = c(0, max(rd) * 1.2))
text(bp, rd + max(rd) * 0.03, as.character(rd), cex = 0.75, font = 2)
dev.off()
cat("  OK\n")

# ================================================================
# Panel 4: Domain Importance (BRCA only)
# ================================================================
cat("=== Fig1B_4: Domain Importance ===\n")
bd <- table(brca$Domain_importance)
names(bd) <- c("Other (0)", "BRC/BRCT (1)", "RING (2)", "DBD (3)")[as.numeric(names(bd)) + 1]

cairo_pdf(file.path(out_dir, "Fig1B4_Domain_Importance.pdf"),
          width = .W, height = .H1, family = "Arial")
par(mar = c(4, 4, 2, 1), mgp = c(2.5, 0.5, 0), family = "Arial",
    cex = 0.75, cex.axis = 0.7, cex.lab = 0.75, cex.main = 0.8)
bp <- barplot(bd, col = .COL$DOMAIN[names(bd)], border = NA,
  ylab = "Number of Variants",
  ylim = c(0, max(bd) * 1.2))
text(bp, bd + max(bd) * 0.03, as.character(bd), cex = 0.75, font = 2)
dev.off()
cat("  OK\n")

# Verify
cat("\n=== Generated ===\n")
for (f in c("Fig1B1_Variants_per_Gene.pdf","Fig1B2_Pathogenic_vs_Benign.pdf",
            "Fig1B3_ClinVar_Review.pdf","Fig1B4_Domain_Importance.pdf")) {
  fp <- file.path(out_dir, f)
  if (file.exists(fp)) {
    fi <- file.info(fp)
    cat(sprintf("  %-45s %5.1f KB  %s\n", f, fi$size/1024, format(fi$mtime, "%H:%M")))
  } else {
    cat(sprintf("  %-45s MISSING\n", f))
  }
}
