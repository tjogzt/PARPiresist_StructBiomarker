#!/usr/bin/env Rscript
# Purpose: Plot Figure 3: FoldX ddG for the 11 structurally mappable variants in the initial 172 cohort.
# Author: Research Team (refactor)
# Created: 2026-12-20
# Inputs: inputs.foldx_results_172; results/intermediate/processed/features_172_variants.csv; dedup_v1_rerun/foldx_subset_ci.csv.
# Outputs: results/figures/Figure3_stability.pdf; results/intermediate/figure_annotations/Figure3_stability.json.
# Usage: Rscript scripts/34_plot_figure3.R --config config/config.yaml
# Refactor: 2026-12-22 English comments added; dense statements were reflowed by parse/deparse without semantic changes.
# Load only the packages required by this analysis step.
suppressMessages({
    library(ggplot2)
    library(data.table)
    library(ggrepel)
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

d <- fread(inp("foldx_results_172"))

dom <- fread(file.path(INT, "processed/features_172_variants.csv"))[, .(Gene, Position, Mutation, 
    Domain, Original_Class)]

d <- merge(d, dom, by = c("Gene", "Position"), all.x = TRUE)

# Fail fast when input row counts or key columns do not match the expected canonical schema.
stopifnot(nrow(d) == 11, all(d$status == "ok"))

d[, `:=`(pdb, ifelse(Gene == "BRCA2", "1N0W", ifelse(Domain == "RING", "1JM7", "1JNX")))]

d[pdb == "1N0W", `:=`(Domain, "BRC4")]

d[, `:=`(Domain, factor(Domain, levels = c("BRCT", "RING", "BRC4")))]

d[, `:=`(Gene, factor(Gene, levels = c("BRCA1", "BRCA2")))]

np <- sum(d$Original_Class != "Benign")

nb <- sum(d$Original_Class == "Benign")

d[, `:=`(Class2, ifelse(Original_Class == "Benign", sprintf("Benign (n = %d)", nb), sprintf("Pathogenic / likely pathogenic (n = %d)", 
    np)))]

d[, `:=`(Class2, factor(Class2, levels = c(sprintf("Pathogenic / likely pathogenic (n = %d)", np), 
    sprintf("Benign (n = %d)", nb))))]

cix <- fread(file.path(INT, "dedup_v1_rerun/foldx_subset_ci.csv"))

mm <- 25.4

p <- ggplot(d, aes(x = Domain, y = foldx_ddg)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") + 
    geom_jitter(aes(shape = Gene, fill = Class2, color = Class2), width = 0.1, size = 3.4, stroke = 0.6) + 
    scale_fill_manual(values = setNames(c("#9D2933", "#FFFFFF"), levels(d$Class2)), name = NULL, 
        drop = FALSE) + scale_color_manual(values = setNames(c("#9D2933", "#177CB0"), levels(d$Class2)), 
    name = NULL, drop = FALSE) + scale_shape_manual(values = c(BRCA1 = 21, BRCA2 = 24), name = NULL) + 
    geom_text_repel(aes(label = Mutation), size = 8/.pt, max.overlaps = 20, min.segment.length = 0.1, 
        point.padding = 0.3, box.padding = 0.4, seed = 49) + labs(x = "Domain", y = "FoldX ΔΔG (kcal/mol)", 
    caption = sprintf("630-cohort FoldX subset: %d/630; AUC %.3f (95%% CI %.3f–%.3f)", cix$n, cix$auc_obs, 
        cix$bootstrap_lo, cix$bootstrap_hi)) + theme_minimal(base_size = 8) + theme(legend.position = "top", 
    legend.text = element_text(size = 8), legend.key.size = unit(3.5, "mm"), legend.box = "horizontal", 
    legend.margin = margin(0, 0, 0, 0), axis.text = element_text(size = 8), axis.title = element_text(size = 8), 
    panel.grid.minor = element_blank(), plot.caption = element_text(size = 7))

# Render the panel to a vector PDF using the configured publication graphics device.
cairo_pdf(file.path(FIG, "Figure3_stability.pdf"), width = 120/mm, height = 95/mm)

# Draw the assembled figure.
print(p)

# Close the graphics device after writing the figure.
dev.off()

write_json(list(figure = "Figure3_stability", n = nrow(d), n_pathogenic = np, n_benign = nb, foldx_subset_n = cix$n, 
    foldx_auc = cix$auc_obs, ci_low = cix$bootstrap_lo, ci_high = cix$bootstrap_hi), file.path(ANN, 
    "Figure3_stability.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)

cat("wrote Figure3_stability.pdf; n=", nrow(d), "P/LP=", np, "benign=", nb, "\n")

