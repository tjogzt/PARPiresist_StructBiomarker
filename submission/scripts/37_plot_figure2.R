#!/usr/bin/env Rscript
# Purpose: Plot Figure 2: BRCA1/BRCA2 domain architecture (two panels A/B; top-20 recurrence panel removed per PARP-VUS-002).
# Author: Research Team (refactor); revised under PARP-VUS-002
# Created: 2026-12-20; revised: 2026-12-20
# Inputs: config domains.brca1/brca2 only.
# Outputs: results/figures/Figure2_domain_architecture.pdf; results/intermediate/figure_annotations/Figure2_domain_architecture.json.
# Usage: Rscript scripts/37_plot_figure2.R --config config/config.yaml
# Refactor: 2026-12-22 English comments added; dense statements were reflowed by parse/deparse without semantic changes.
# Load only the packages required by this analysis step.
suppressMessages({
    library(ggplot2)
    library(patchwork)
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

FIG <- res_path(cfg$paths$figures_dir)

INT <- res_path(cfg$paths$intermediate_dir)

ANN <- file.path(INT, "figure_annotations")

dir.create(FIG, recursive = TRUE, showWarnings = FALSE)

dir.create(ANN, recursive = TRUE, showWarnings = FALSE)

build_domains <- function(d, gene) {
    out <- list()
    for (nm in names(d)) {
        v <- unlist(d[[nm]])
        if (length(v) >= 2) 
            out[[length(out) + 1]] <- data.frame(Gene = gene, Domain = nm, start = as.numeric(v[1]), 
                end = as.numeric(v[2]))
    }
    do.call(rbind, out)
}

d1 <- build_domains(cfg$domains$brca1, "BRCA1")

d2 <- build_domains(cfg$domains$brca2, "BRCA2")

# Fail fast when input row counts or key columns do not match the expected canonical schema.
stopifnot(nrow(d1) > 0, nrow(d2) > 0)

theme_dom <- theme_classic(base_size = 9) + theme(legend.position = "bottom", legend.text = element_text(size = 6.5), 
    legend.title = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
    plot.title = element_text(size = 10, face = "bold"), plot.margin = margin(6, 10, 6, 6))

pA <- ggplot(d1, aes(x = start, xend = end, y = 0, yend = 0, colour = Domain)) + geom_segment(linewidth = 5, 
    lineend = "round") + scale_x_continuous(limits = c(0, 1863), breaks = seq(0, 1800, 300)) + labs(x = "Amino acid position", 
    y = NULL, title = "BRCA1 domain structure") + theme_dom

pB <- ggplot(d2, aes(x = start, xend = end, y = 0, yend = 0, colour = Domain)) + geom_segment(linewidth = 5, 
    lineend = "round") + scale_x_continuous(limits = c(0, 3418), breaks = seq(0, 3000, 500)) + labs(x = "Amino acid position", 
    y = NULL, title = "BRCA2 domain structure") + theme_dom

fig <- (pA/pB) + plot_layout(heights = c(1, 1)) + plot_annotation(tag_levels = "A")

ggsave(file.path(FIG, "Figure2_domain_architecture.pdf"), fig, width = 7.3, height = 4.6, device = cairo_pdf)

write_json(list(figure = "Figure2_domain_architecture", content = "domain_architecture_only", n_panels = 2L, 
    panels = list(list(panel = "A", gene = "BRCA1", title = "BRCA1 domain structure", n_domains = nrow(d1)), 
        list(panel = "B", gene = "BRCA2", title = "BRCA2 domain structure", n_domains = nrow(d2)))), 
    # Construct output and input locations with platform-independent path joins.
    file.path(ANN, "Figure2_domain_architecture.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)

cat("wrote Figure2_domain_architecture.pdf: domain-only panels A/B; BRCA1 domains", nrow(d1), "BRCA2 domains", 
    nrow(d2), "\n")

