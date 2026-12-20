#!/usr/bin/env Rscript
# -------------------------------------------------------------------------
# Create the research extension roadmap.
# Builds roadmap data and a simplified Gantt chart.
# -------------------------------------------------------------------------

# cat("=== 创建研究扩展路线图 ===\n\n")

# suppressPackageStartupMessages({
# library(ggplot2)
# library(dplyr)
# })

# Create roadmap data
# roadmap <- data.frame(
# phase = c("Phase 1\n(当前)", "Phase 1\n(当前)", 
# "Phase 2\n(短期)", "Phase 2\n(短期)", "Phase 2\n(短期)",
# "Phase 3\n(中期)", "Phase 3\n(中期)", "Phase 3\n(中期)",
# "Phase 4\n(长期)", "Phase 4\n(长期)"),
# task = c("HRD-BRCA分析", "W1837L结构分析",
# "其他HRD基因", "CNV-HRD整合", "突变特征分析",
# "多队列验证", "MD模拟", "ML预测模型",
# "功能实验", "治疗前/后配对"),
# priority = c(5, 5, 5, 4, 4, 5, 4, 4, 5, 5),
# feasibility = c(5, 5, 5, 4, 4, 3, 3, 4, 2, 2),
# impact = c(4, 4, 5, 5, 4, 5, 4, 4, 5, 5),
# status = c("完成", "完成", "可开始", "可开始", "可开始",
# "需申请", "需资源", "可开始", "需合作", "需样本")
# )

# Simplified Gantt chart
# cairo_pdf("results/figures/fig_research_roadmap.pdf",
# width = 140/25.4, height = 100/25.4)

# p <- ggplot(roadmap, aes(x = phase, y = reorder(task, priority))) +
# geom_point(aes(size = priority, color = status), alpha = 0.7) +
# scale_size_continuous(range = c(3, 8), name = "Priority\n(1-5)") +
# scale_color_manual(values = c("完成" = "#4DAF4A",
# "可开始" = "#377EB8",
# "需申请" = "#FF7F00",
# "需资源" = "#FF7F00",
# "需合作" = "#E41A1C",
# "需样本" = "#E41A1C")) +
# labs(x = "", y = "", title = "Research Extension Roadmap") +
# theme_bw(base_size = 7) +
# theme(legend.position = "right",
# panel.grid.minor = element_blank(),
# plot.title = element_text(face = "bold", hjust = 0.5),
# axis.text.x = element_text(face = "bold"))

# print(p)
# dev.off()

# cat("✓ 研究路线图已保存\n")
# cat("\n路线图内容:\n")
# print(roadmap[, c("phase", "task", "status")])
