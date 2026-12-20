# =============================================================================
# Project: PARP Inhibitor Resistance Structural Biomarker Study
# Purpose: Generate main figures for manuscript
# Author: Research Team
# Date: 2026-05-13
# =============================================================================

# Load Configuration
tryCatch(source("config/project_config.R"), error=function(e) source("../config/project_config.R"))

cat("=== Step 7: Main Figures Generation ===\n")

library(ggplot2)
library(patchwork)

# Set theme
theme_set(theme_bw(base_size = FONT_SIZE_BASE) +
  theme(
    panel.grid.minor = element_blank(),
    axis.line = element_line(linewidth = LINE_WIDTH_AXIS),
    plot.margin = margin(5, 5, 5, 5, "pt")
  ))

# -----------------------------------------------------------------------------
# Figure 1: BRCA Mutation Distribution in TCGA-OV
# -----------------------------------------------------------------------------

cat("  Generating Figure 1: BRCA Mutation Distribution...\n")

# Load TCGA BRCA mutations
brca_mut <- readRDS("data/processed/brca_mutations_tcga_ov.rds")

# Create mutation type summary
mut_summary <- as.data.frame(table(brca_mut$Hugo_Symbol, brca_mut$Variant_Classification))
colnames(mut_summary) <- c("Gene", "Type", "Count")

# Filter non-zero
mut_summary <- mut_summary[mut_summary$Count > 0, ]

# Plot
p1 <- ggplot(mut_summary, aes(x = Gene, y = Count, fill = Type)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_brewer(palette = "Set2") +
  labs(x = NULL, y = "Mutation Count", fill = "Type") +
  theme(legend.position = "right") +
  guides(fill = guide_legend(keyheight = unit(3, "mm")))

# Save
fig1_path <- file.path(DIR_FIGURES, "Fig1_brca_mutation_distribution.pdf")
cairo_pdf(fig1_path, width = PANEL_W_SINGLE, height = PANEL_H_SMALL)
print(p1)
dev.off()

cat(sprintf("    Saved: %s\n", basename(fig1_path)))

# -----------------------------------------------------------------------------
# Figure 2: BRCA Domain Structure Schematic
# -----------------------------------------------------------------------------

cat("  Generating Figure 2: BRCA Domain Structure...\n")

# Load domain definitions
domains <- readRDS("data/processed/brca_domain_definitions.rds")

# Create schematic for BRCA1
brca1_domains <- domains[domains$gene == "BRCA1", ]
brca1_domains$ymin <- 0.3
brca1_domains$ymax <- 0.7

# Scale to 0-1
brca1_domains$xmin <- brca1_domains$start / 1863
brca1_domains$xmax <- brca1_domains$end / 1863

p2 <- ggplot(brca1_domains) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = domain),
            color = "black", linewidth = 0.3) +
  geom_rect(aes(xmin = 0, xmax = 1, ymin = 0.35, ymax = 0.65),
            fill = NA, color = "black", linewidth = 0.3, inherit.aes = FALSE) +
  scale_fill_brewer(palette = "Set1") +
  coord_cartesian(xlim = c(-0.05, 1.05), ylim = c(0, 1)) +
  scale_x_continuous(labels = function(x) round(x * 1863)) +
  labs(x = "Amino Acid Position", fill = "Domain", title = "BRCA1 Domain Structure") +
  theme_void() +
  theme(
    legend.position = "bottom",
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

fig2_path <- file.path(DIR_FIGURES, "Fig2_brca1_domain_structure.pdf")
cairo_pdf(fig2_path, width = PANEL_W_SINGLE, height = PANEL_H_SMALL)
print(p2)
dev.off()

cat(sprintf("    Saved: %s\n", basename(fig2_path)))

# -----------------------------------------------------------------------------
# Figure 3: Resistance Mechanism Overview
# -----------------------------------------------------------------------------

cat("  Generating Figure 3: Resistance Mechanism Overview...\n")

# Load resistance mechanisms
mechanisms <- readRDS("data/processed/resistance_mechanisms.rds")

# Create summary table
mech_df <- data.frame(
  Mechanism = names(mechanisms),
  Description = sapply(mechanisms, function(x) x$mechanism),
  Impact = sapply(mechanisms, function(x) x$clinical_impact)
)
rownames(mech_df) <- NULL

# Simple bar plot of mechanism types
mech_df$Mechanism <- gsub("_", " ", mech_df$Mechanism)

p3 <- ggplot(mech_df, aes(x = reorder(Mechanism, seq_along(Mechanism)), y = 1)) +
  geom_col(fill = COLOR_PRIMARY$sensitive, width = 0.7) +
  geom_text(aes(label = substr(Mechanism, 1, 20)), hjust = -0.1, size = 2.5) +
  coord_flip() +
  labs(x = NULL, y = NULL, title = "PARPi Resistance Mechanisms") +
  theme_void() +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

fig3_path <- file.path(DIR_FIGURES, "Fig3_resistance_mechanisms.pdf")
cairo_pdf(fig3_path, width = PANEL_W_SINGLE, height = PANEL_H_SMALL)
print(p3)
dev.off()

cat(sprintf("    Saved: %s\n", basename(fig3_path)))

# -----------------------------------------------------------------------------
# Summary
# -----------------------------------------------------------------------------

cat("\n  === Figure Generation Summary ===\n")
figures <- list.files(DIR_FIGURES, pattern = "\\.pdf$", full.names = FALSE)
for (f in figures) {
  cat(sprintf("    %s\n", f))
}
cat("  =================================\n\n")

cat("Step 7 Complete\n")
