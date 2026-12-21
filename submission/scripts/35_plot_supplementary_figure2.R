#!/usr/bin/env Rscript
# Purpose: Plot Supplementary Figure S2: GDSC2 olaparib usable IC50 scarcity (curated frozen truth table).
# Author: Research Team (refactor)
# Created: 2026-12-20
# Inputs: results/intermediate/processed/gdsc2_brca_ic50.csv if regenerated, else inputs.gdsc2_truth_table (curated frozen).
# Outputs: results/figures/Supplementary_Fig2_GDSC2_olaparib.pdf; results/intermediate/figure_annotations/Supplementary_Fig2_GDSC2_olaparib.json.
# Usage: Rscript scripts/35_plot_supplementary_figure2.R --config config/config.yaml
# Refactor: 2026-12-22 English comments added; dense statements were reflowed by parse/deparse without semantic changes.
# Load only the packages required by this analysis step.
suppressMessages({
    library(ggplot2)
    library(data.table)
    library(gridExtra)
    library(yaml)
    library(jsonlite)
})

# Resolve the script directory so the project root is independent of the caller current working directory.
argv_all <- commandArgs(trailingOnly = FALSE)

file_arg <- grep("^--file=", argv_all, value = TRUE)

root <- if (length(file_arg)) dirname(dirname(normalizePath(sub("^--file=", "", file_arg[1])))) else normalizePath(".")

argv <- commandArgs(trailingOnly = TRUE)

ci <- which(argv == "--config")

cfg_path <- if (length(ci) && length(argv) > ci[1]) argv[ci[1] + 1] else file.path(root, "config/config.yaml")

# Read all paths, cohort expectations, thresholds, seeds and model parameters from the centralized YAML configuration.
cfg <- yaml::read_yaml(cfg_path)

# Convert configured relative paths into absolute paths anchored at the submission root.
res_path <- function(x) if (grepl("^/", x)) x else file.path(root, x)

data_dir <- res_path(cfg$paths$data_dir)

inp <- function(k) {
    x <- cfg$inputs[[k]]
    if (grepl("^/", x)) 
        x
    else file.path(data_dir, x)
}

INT <- res_path(cfg$paths$intermediate_dir)

FIG <- res_path(cfg$paths$figures_dir)

dir.create(FIG, recursive = TRUE, showWarnings = FALSE)

ANN <- file.path(INT, "figure_annotations")

dir.create(ANN, recursive = TRUE, showWarnings = FALSE)

cand <- file.path(INT, "processed/gdsc2_brca_ic50.csv")

gpath <- if (file.exists(cand)) cand else inp("gdsc2_truth_table")

if (!file.exists(gpath)) stop("ERROR: no GDSC truth table available")

d <- fread(gpath)

d[, `:=`(group, ifelse(trunc == TRUE, "BRCA truncating", "Wild-type"))]

d[, `:=`(group, factor(group, levels = c("BRCA truncating", "Wild-type")))]

d[, `:=`(ic50_plot, ifelse(is.finite(ic50) & ic50 > 0 & ic50 <= 100, ic50, NA_real_))]

usable <- d[!is.na(ic50_plot)]

cnt <- usable[, .(n_usable = .N), by = group]

cnt <- cnt[match(c("BRCA truncating", "Wild-type"), cnt$group)]

nt <- cnt$n_usable[cnt$group == "BRCA truncating"]

nw <- cnt$n_usable[cnt$group == "Wild-type"]

mm <- 25.4

pa <- ggplot(usable, aes(x = group, y = ic50_plot)) + geom_boxplot(outlier.shape = NA, width = 0.5, 
    linewidth = 0.3, fill = c(`BRCA truncating` = "#C23531", `Wild-type` = "#3D6BA8")) + geom_jitter(width = 0.15, 
    size = 0.5, alpha = 0.4) + annotate("text", x = 1, y = max(usable$ic50_plot) * 0.95, label = sprintf("n = %d usable IC50", 
    nt), size = 7/.pt) + labs(x = NULL, y = "Olaparib IC50 (μM; usable ≤100 μM)") + theme_minimal(base_size = 7) + 
    theme(legend.position = "none", axis.text = element_text(size = 7), axis.title = element_text(size = 7), 
        panel.grid.minor = element_blank())

pb <- ggplot(cnt, aes(x = group, y = n_usable, fill = group)) + geom_col(width = 0.6, color = "grey30", 
    linewidth = 0.3) + geom_text(aes(label = n_usable), vjust = -0.3, size = 8/.pt) + scale_fill_manual(values = c(`BRCA truncating` = "#C23531", 
    `Wild-type` = "#3D6BA8")) + scale_y_continuous(expand = expansion(mult = c(0, 0.08))) + labs(x = NULL, 
    y = "Cell lines with usable IC50 (≤100 μM)") + theme_minimal(base_size = 8) + theme(legend.position = "none", 
    axis.text = element_text(size = 8), axis.title = element_text(size = 8), plot.margin = margin(4, 
        4, 4, 4))

# Render the panel to a vector PDF using the configured publication graphics device.
cairo_pdf(file.path(FIG, "Supplementary_Fig2_GDSC2_olaparib.pdf"), width = 180/mm, height = 85/mm)

grid.arrange(pa, pb, ncol = 2, widths = c(1, 1))

# Close the graphics device after writing the figure.
dev.off()

write_json(list(figure = "Supplementary_Fig2_GDSC2_olaparib", total = nrow(d), truncating = sum(d$trunc), 
    wild_type = sum(!d$trunc), usable_truncating = nt, usable_wild_type = nw, source = basename(gpath)), 
    # Construct output and input locations with platform-independent path joins.
    file.path(ANN, "Supplementary_Fig2_GDSC2_olaparib.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)

cat("wrote S2; usable", nt, nw, "source", basename(gpath), "\n")

