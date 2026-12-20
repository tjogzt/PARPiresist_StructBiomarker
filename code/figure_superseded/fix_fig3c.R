## Fig3C v2: Pan-Gene AUC Barplot — ggplot, error bars, SD labels
library(ggplot2)

setwd("~/jcode/PARPiresist_StructBiomarker")
out_dir <- "results/figures/revised_final"
mm2inch <- function(mm) mm / 25.4

.HALF_W <- 85 / 25.4 * 1.3
.BASE_FS <- 7

# ── Data (from pan_gene_final_summary.csv) ──────────────────────
df <- data.frame(
  Model = c("BRCA1/2\n(n=644)", "ATM\n(n=202)", "8 non-BRCA\n(n=342)", "All 10 genes\n(n=986)"),
  AUC   = c(0.836, 0.863, 0.867, 0.801),
  SD    = c(0.033, 0.088, 0.048, 0.016),
  stringsAsFactors = FALSE
)
df$Model <- factor(df$Model, levels = df$Model)

# Color: highlight ATM (best single-gene) & non-BRCA (best pooled)
.cols <- c("#7BA3CC", "#C23531", "#C23531", "#3D6BA8")

# ── Plot ────────────────────────────────────────────────────────
p <- ggplot(df, aes(x = Model, y = AUC)) +
  geom_col(aes(fill = Model), width = 0.65, alpha = 0.9) +
  geom_errorbar(aes(ymin = AUC - SD, ymax = AUC + SD),
                width = 0.15, linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.3f", AUC), y = AUC + SD + 0.03),
            size = .BASE_FS / .pt, fontface = "bold", vjust = 0) +
  geom_text(aes(label = sprintf("\u00b1%.3f", SD), y = AUC + SD + 0.03, x = as.numeric(Model) + 0.25),
            size = .BASE_FS / .pt, vjust = 0, hjust = 0, color = "gray40") +
  scale_fill_manual(values = .cols) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.22)),
                     limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  geom_hline(yintercept = 0.5, linetype = "dotted", color = "#D5D0C8", linewidth = 0.4) +
  geom_hline(yintercept = 0.8, linetype = "dashed", color = "#C23531", linewidth = 0.4) +
  annotate("text", x = 0.55, y = 0.48, label = "AUC=0.5 (Random)", hjust = 0,
           size = .BASE_FS / .pt, color = "#B5A050") +
  annotate("text", x = 0.55, y = 0.82, label = "AUC=0.8 (Clinical)", hjust = 0,
           size = .BASE_FS / .pt, color = "#C23531", vjust = 1.5) +
  labs(x = "", y = "AUC (5-fold CV)",
       title = "Pan-Gene XGBoost Performance") +
  theme_minimal(base_size = .BASE_FS) +
  theme(
    axis.text = element_text(size = .BASE_FS, color = "black"),
    axis.title.y = element_text(size = .BASE_FS),
    plot.title = element_text(size = .BASE_FS + 1, face = "bold", hjust = 0.5),
    legend.position = "none",
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5, 8, 2, 2, unit = "pt"),
    axis.line = element_line(linewidth = 0.3, color = "black"),
    axis.ticks = element_line(linewidth = 0.3, color = "black")
  )

cairo_pdf(file.path(out_dir, "Fig3C_PanGene_AUC.pdf"),
          width = .HALF_W, height = mm2inch(75), family = "Arial")
print(p)
dev.off()

fi <- file.info(file.path(out_dir, "Fig3C_PanGene_AUC.pdf"))
cat(sprintf("Fig3C  %5.1f KB  %s\n", fi$size/1024, format(fi$mtime, "%H:%M:%S")))
