#!/usr/bin/env Rscript
# Purpose: Plot Figure 4 (ROC, seed AUC distribution, importance, ablation) with labels computed from results.
# Author: Research Team (refactor)
# Created: 2026-12-20
# Inputs: results/intermediate/dedup_v1_rerun/{brca630_six_oof_seed49,cv_per_fold_all,brca630_six_feature_importance,ablation_630}.csv.
# Outputs: results/figures/Figure4_ML_model.pdf; results/intermediate/figure_annotations/Figure4_ML_model.json.
# Usage: Rscript scripts/32_plot_figure4.R --config config/config.yaml
# Refactor: 2026-12-22 English comments added; dense statements were reflowed by parse/deparse without semantic changes.
# Load only the packages required by this analysis step.
suppressMessages({
    library(ggplot2)
    library(patchwork)
    library(pROC)
    library(dplyr)
    library(scales)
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

INT <- res_path(cfg$paths$intermediate_dir)

D <- file.path(INT, "dedup_v1_rerun")

FIG <- res_path(cfg$paths$figures_dir)

dir.create(FIG, recursive = TRUE, showWarnings = FALSE)

ANN <- file.path(INT, "figure_annotations")

dir.create(ANN, recursive = TRUE, showWarnings = FALSE)

th <- theme_classic(base_size = 8) + theme(plot.tag = element_text(face = "bold", size = 10), axis.title = element_text(size = 8), 
    axis.text = element_text(size = 7), legend.text = element_text(size = 6.5), legend.title = element_text(size = 7), 
    plot.title = element_text(size = 8.5, face = "bold"), plot.margin = margin(4, 8, 4, 4))

oof <- read.csv(file.path(D, "brca630_six_oof_seed49.csv"))

r <- roc(oof$Label, oof$oof_prob, quiet = TRUE)

auc_oof <- as.numeric(auc(r))

rocdf <- data.frame(fpr = 1 - r$specificities, tpr = r$sensitivities)

p1 <- ggplot(rocdf, aes(fpr, tpr)) + geom_abline(linetype = 2, colour = "grey70", linewidth = 0.4) + 
    geom_path(colour = "#B33A3A", linewidth = 0.8) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) + 
    scale_x_continuous(breaks = seq(0, 1, 0.25)) + scale_y_continuous(breaks = seq(0, 1, 0.25)) + 
    labs(x = "1 − specificity", y = "Sensitivity", title = "ROC (seed-49 out-of-fold)") + annotate("text", 
    x = 0.62, y = 0.24, label = sprintf("AUC = %.3f", auc_oof), colour = "#B33A3A", size = 2.8) + 
    th

pf <- read.csv(file.path(D, "cv_per_fold_all.csv")) %>% filter(model %in% c("brca630_six", "brca630_seven"))

sm <- pf %>% group_by(model, seed) %>% summarise(auc = mean(auc), .groups = "drop") %>% mutate(model_lab = factor(recode(model, 
    brca630_six = "Six (primary)", brca630_seven = "Seven (+Review_score)"), levels = c("Six (primary)", 
    "Seven (+Review_score)")))

lab <- sm %>% group_by(model_lab) %>% summarise(m = mean(auc), s = sd(auc), .groups = "drop")

p2 <- ggplot(sm, aes(model_lab, auc, fill = model_lab)) + geom_boxplot(width = 0.48, outlier.shape = NA, 
    alpha = 0.3, linewidth = 0.35) + geom_jitter(width = 0.09, height = 0, size = 0.8, alpha = 0.7) + 
    scale_fill_manual(values = c(`Six (primary)` = "#2C7FB8", `Seven (+Review_score)` = "#7F7F7F"), 
        guide = "none") + scale_y_continuous(limits = c(0.852, 0.897), breaks = seq(0.86, 0.89, 0.01), 
    oob = scales::squish) + labs(x = NULL, y = "Mean fold AUC per seed", title = "30 repeated CV seeds") + 
    annotate("text", x = 1, y = 0.8915, label = sprintf("%.3f ± %.3f", lab$m[lab$model_lab == "Six (primary)"], 
        lab$s[lab$model_lab == "Six (primary)"]), size = 2.7) + annotate("text", x = 2, y = 0.8915, 
    label = sprintf("%.3f ± %.3f", lab$m[lab$model_lab == "Seven (+Review_score)"], lab$s[lab$model_lab == 
        "Seven (+Review_score)"]), size = 2.7) + th + theme(axis.text.x = element_text(size = 7))

imp <- read.csv(file.path(D, "brca630_six_feature_importance.csv"))

labmap3 <- c(BLOSUM62 = "BLOSUM62", Grantham = "Grantham distance", Combined_score = "Combined score", 
    Domain_importance = "Domain importance", In_functional_domain = "In functional domain", Is_PPI_interface = "PPI interface")

imp$FeatureLabel <- factor(unname(labmap3[imp$Feature]), levels = unname(labmap3[imp$Feature][order(imp$Gain_pct)]))

imp$Class <- c("Sequence", "Sequence", "Sequence", "Domain annotation", "Domain annotation", "Interface")[match(imp$Feature, 
    c("BLOSUM62", "Grantham", "Combined_score", "Domain_importance", "In_functional_domain", "Is_PPI_interface"))]

imp$lab <- sprintf("%.1f%%", imp$Gain_pct)

p3 <- ggplot(imp, aes(Gain_pct, FeatureLabel, fill = Class)) + geom_col(width = 0.65) + geom_text(aes(label = lab), 
    hjust = -0.12, size = 2.7) + scale_fill_manual(values = c(Sequence = "#2C7FB8", `Domain annotation` = "#C9473C", 
    Interface = "#D79B2E")) + scale_x_continuous(expand = expansion(mult = c(0, 0.18)), breaks = c(0, 
    10, 20, 30, 40)) + labs(x = "Feature importance (gain, %)", y = NULL, title = "Feature importance (six-feature model)", 
    fill = "Feature class") + th + theme(legend.position = "bottom", legend.direction = "horizontal")

ab <- read.csv(file.path(D, "ablation_630.csv"))

labmap <- c(six_full = "Six-feature (full)", drop_BLOSUM62 = "−BLOSUM62", drop_Grantham = "−Grantham", 
    drop_Combined = "−Combined score", drop_DomainImp = "−Domain importance", drop_InDomain = "−In-functional domain", 
    drop_PPI = "−PPI interface", drop_sequence_group = "−Sequence group (n=3)", drop_domain_group = "−Domain group (n=4)", 
    keep_sequence_only = "Sequence only (n=3)")

ab$Model <- factor(labmap[ab$model], levels = rev(labmap[c("six_full", "drop_BLOSUM62", "drop_Grantham", 
    "drop_Combined", "drop_DomainImp", "drop_InDomain", "drop_PPI", "drop_sequence_group", "drop_domain_group", 
    "keep_sequence_only")]))

p4 <- ggplot(ab, aes(auc_mean, Model)) + geom_point(size = 1.5, colour = "#333333") + geom_errorbarh(aes(xmin = auc_lo, 
    xmax = auc_hi), height = 0.25, linewidth = 0.35, colour = "#777777") + geom_text(aes(label = sprintf("%.2f", 
    auc_mean)), hjust = -0.3, size = 2.5) + scale_x_continuous(limits = c(0.685, 0.89), breaks = seq(0.7, 
    0.85, 0.05), oob = scales::squish) + labs(x = "AUC (mean ± 95% seed quantile)", y = NULL, title = "Ablation of the six-feature model") + 
    th + theme(axis.text.y = element_text(size = 6.5))

fig <- (p1 | p2)/(p3 | p4) + plot_layout(heights = c(1, 1.05)) + plot_annotation(tag_levels = "a", 
    theme = theme(plot.margin = margin(0, 0, 0, 0)))

ggsave(file.path(FIG, "Figure4_ML_model.pdf"), fig, width = 7.3, height = 5.7, device = cairo_pdf)

write_json(list(figure = "Figure4_ML_model", oof_auc = auc_oof, six_seed_auc_mean = lab$m[lab$model_lab == 
    "Six (primary)"], six_seed_auc_sd = lab$s[lab$model_lab == "Six (primary)"], seven_seed_auc_mean = lab$m[lab$model_lab == 
    "Seven (+Review_score)"], seven_seed_auc_sd = lab$s[lab$model_lab == "Seven (+Review_score)"], 
    n_oof = nrow(oof), n_ablation = nrow(ab)), file.path(ANN, "Figure4_ML_model.json"), auto_unbox = TRUE, 
    pretty = TRUE, digits = NA)

cat("wrote Figure4_ML_model.pdf; OOF AUC", round(auc_oof, 3), "\n")

