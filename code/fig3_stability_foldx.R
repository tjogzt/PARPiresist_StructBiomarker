## Fig3: Real FoldX 5.1 BuildModel ΔΔG for the 11 structurally mappable BRCA variants
## Source: results/foldx_buildmodel_172_results.csv (RepairPDB + BuildModel, 5 runs mean)
suppressMessages({library(ggplot2); library(data.table); library(ggrepel)})
set.seed(49)

d <- fread("results/foldx_buildmodel_172_results.csv")
dom <- fread("data/processed/features_172_variants.csv")[, .(Gene, Position, Mutation, Domain, Original_Class)]
d <- merge(d, dom, by = c("Gene", "Position"), all.x = TRUE)
d[, pdb := ifelse(Gene == "BRCA2", "1N0W", ifelse(Domain == "RING", "1JM7", "1JNX"))]
d[pdb == "1N0W", Domain := "BRC4"]
d[, Domain := factor(Domain, levels = c("BRCT", "RING", "BRC4"))]
d[, Gene := factor(Gene, levels = c("BRCA1", "BRCA2"))]
d[, Class2 := ifelse(Original_Class == "Benign", "Benign (n = 1)",
                     "Pathogenic / likely pathogenic (n = 10)")]
d[, Class2 := factor(Class2, levels = c("Pathogenic / likely pathogenic (n = 10)",
                                        "Benign (n = 1)"))]

mm <- 25.4
p <- ggplot(d, aes(x = Domain, y = foldx_ddg)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
  geom_jitter(aes(shape = Gene, fill = Class2, color = Class2),
              width = 0.10, size = 3.4, stroke = 0.6) +
  scale_fill_manual(values = c("Pathogenic / likely pathogenic (n = 10)" = "#9D2933",
                               "Benign (n = 1)" = "#FFFFFF"),
                    name = NULL, drop = FALSE) +
  scale_color_manual(values = c("Pathogenic / likely pathogenic (n = 10)" = "#9D2933",
                                "Benign (n = 1)" = "#177CB0"),
                     name = NULL, drop = FALSE) +
  scale_shape_manual(values = c("BRCA1" = 21, "BRCA2" = 24), name = NULL) +
  geom_text_repel(aes(label = Mutation), size = 8 / .pt,
                  max.overlaps = 20, min.segment.length = 0.1,
                  point.padding = 0.3, box.padding = 0.4, seed = 49) +
  labs(x = "Domain", y = "FoldX \u0394\u0394G (kcal/mol)") +
  theme_minimal(base_size = 8) +
  theme(legend.position = "top",
        legend.text = element_text(size = 8),
        legend.key.size = unit(3.5, "mm"),
        legend.box = "horizontal",
        legend.margin = margin(0, 0, 0, 0),
        axis.text = element_text(size = 8),
        axis.title = element_text(size = 8),
        panel.grid.minor = element_blank())

out <- "submission_preparation/my_manuscript/figures_final/Figure3_stability.pdf"
cairo_pdf(out, width = 120 / mm, height = 95 / mm, family = "Arial")
print(p)
dev.off()
cat("Fig3 (FoldX) saved:", out, "\n")
