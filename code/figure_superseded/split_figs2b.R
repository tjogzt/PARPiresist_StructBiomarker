## Split FigS2B into S2B (ΔΔG bars) and S2C (protein map)
## N1910S label placed below point to avoid overlap
library(ggplot2); library(dplyr); library(cowplot); library(tidyr)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"

brca1_data <- data.frame(
  gene = "BRCA1", mutation = "W1837L", domain = "BRCT2",
  ddg = 5.36, effect = "Highly destabilizing",
  clinical = "Pathogenic", position = 1837)

brca2_data <- data.frame(
  gene = "BRCA2",
  mutation = c("T1225K", "K1638E", "N1910S"),
  domain = c("BRC repeats", "BRC repeats", "BRC repeats"),
  ddg = c(3.96, 0.80, 1.85),
  effect = c("Highly destabilizing", "Slightly destabilizing", "Moderately destabilizing"),
  clinical = c("Unknown", "Unknown", "Unknown"),
  position = c(1225, 1638, 1910))

plot_data <- rbind(brca1_data, brca2_data) %>%
  mutate(gene_mut = paste(gene, mutation, sep = "\n"),
         effect_type = case_when(
           grepl("Highly", effect) ~ "Highly destabilizing",
           grepl("Slightly", effect) ~ "Slightly destabilizing",
           TRUE ~ "Moderately destabilizing"))

# ── FigS2B: ΔΔG bar chart ──────────────────────────────────────
p1 <- ggplot(plot_data, aes(x = gene_mut, y = ddg, fill = effect_type)) +
  geom_bar(stat = "identity", alpha = 0.8, width = 0.7) +
  geom_hline(yintercept = 2, linetype = "dashed", color = "red", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", ddg)), vjust = -0.5, size = 7/3) +
  scale_fill_manual(values = c("Highly destabilizing" = "#E41A1C",
                                "Moderately destabilizing" = "#FF7F00",
                                "Slightly destabilizing" = "#4DAF4A")) +
  labs(x = "", y = expression(Delta*Delta*"G (kcal/mol)"),
       title = "BRCA1/2: Predicted Stability Changes") +
  annotate("text", x = 0.5, y = 2.5, label = "Pathogenic threshold",
           color = "red", size = 7/3, hjust = 0) +
  theme_classic(base_size = 7) +
  theme(legend.position = c(0.7, 0.9),
        legend.background = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(size = 5),
        plot.title = element_text(face = "bold", hjust = 0.5),
        axis.text.x = element_text(size = 6))

cairo_pdf(file.path(out_dir, "FigS2B_BRCA1vsBRCA2.pdf"),
          width = 90/25.4, height = 80/25.4)
print(p1)
dev.off()
cat("FigS2B done\n")

# ── FigS2C: Protein position map (N1910S below point) ───────────
plot_data_domains <- plot_data %>%
  mutate(protein_length = ifelse(gene == "BRCA1", 1863, 3418),
         rel_position = position / protein_length,
         vjust_val = ifelse(mutation == "N1910S", 1.5, -1))

p2 <- ggplot(plot_data_domains) +
  geom_rect(aes(xmin = 0, xmax = 1, ymin = gene, ymax = gene),
            fill = "gray90", height = 0.1,
            data = data.frame(gene = c("BRCA1", "BRCA2"))) +
  geom_point(aes(x = rel_position, y = gene, color = effect_type, size = ddg)) +
  geom_text(aes(x = rel_position, y = gene, label = mutation, vjust = vjust_val),
            size = 6/3) +
  scale_color_manual(values = c("Highly destabilizing" = "#E41A1C",
                                 "Moderately destabilizing" = "#FF7F00",
                                 "Slightly destabilizing" = "#4DAF4A")) +
  scale_size_continuous(range = c(2, 5), name = expression(Delta*Delta*"G")) +
  labs(x = "Relative Position in Protein", y = "",
       title = "BRCA1/2: Mutation Locations") +
  theme_classic(base_size = 7) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", hjust = 0.5),
        axis.text.y = element_text(face = "bold"))

cairo_pdf(file.path(out_dir, "FigS2C_Mutation_Positions.pdf"),
          width = 90/25.4, height = 80/25.4)
print(p2)
dev.off()
cat("FigS2C done\n")
