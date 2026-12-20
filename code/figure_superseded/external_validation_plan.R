#!/usr/bin/env R
# External validation feasibility assessment

cat("============================================================================\n")
cat("=== 外部验证可行性评估 ===\n")
cat("============================================================================\n\n")

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

# ============================================================================
# Assess available external data sources
# ============================================================================

cat("📊 可用外部数据源评估:\n\n")

# 1. ICGC data
cat("1. ICGC (International Cancer Genome Consortium)\n")
cat("   数据类型: 突变、临床、表达\n")
cat("   访问方式: 可通过ICGC数据门户下载\n")
cat("   网址: https://dcc.icgc.org/\n")
cat("   适用性: ⭐⭐⭐⭐⭐ (最佳选择)\n")
cat("   需要下载:\n")
cat("   - BRCA突变数据 (卵巢癌队列)\n")
cat("   - HRD评分或相关数据\n")
cat("   - 临床生存数据\n\n")

# 2. cBioPortal data
cat("2. cBioPortal (已有部分数据可验证)\n")
cat("   数据类型: 突变、临床\n")
cat("   访问方式: 直接API调用或网站下载\n")
cat("   网址: https://www.cbioportal.org/\n")
cat("   适用性: ⭐⭐⭐⭐ (快速验证)\n")
cat("   可用队列:\n")
cat("   - Ovarian Cancer (TCGA, MSK-IMPACT)\n")
cat("   - Breast Cancer (多个队列)\n")
cat("   - Pan-cancer数据\n\n")

# 3. Public literature data
cat("3. 文献公开数据\n")
cat("   来源: 已发表PARPi研究\n")
cat("   访问方式: 文献补充材料/GEO\n")
cat("   适用性: ⭐⭐⭐⭐ (特定验证)\n")
cat("   推荐文献:\n")
cat("   - Telli et al. 2016 (HRD与PARPi响应)\n")
cat("   - Coleman et al. 2019 (PAOLA-1试验)\n")
cat("   - Moore et al. 2018 (SOLO1试验)\n\n")

# 4. GEO data
cat("4. GEO (Gene Expression Omnibus)\n")
cat("   数据类型: 表达谱、突变\n")
cat("   访问方式: 直接下载\n")
cat("   网址: https://www.ncbi.nlm.nih.gov/geo/\n")
cat("   适用性: ⭐⭐⭐ (表达验证)\n")
cat("   可用数据集:\n")
cat("   - GSE9891 (卵巢癌基因表达)\n")
cat("   - GSE32062 (卵巢癌表达+临床)\n")
cat("   - GSE63885 (BRCA突变卵巢癌)\n\n")

# 5. Analysis of existing data
cat("5. 基于已有数据的交叉验证\n")
cat("   方法: 使用不同TCGA队列互为验证\n")
cat("   适用性: ⭐⭐⭐⭐⭐ (立即可行)\n")
cat("   方案:\n")
cat("   - 训练集: TCGA Pan-Cancer (已完成)\n")
cat("   - 验证集1: TCGA-OV单独队列\n")
cat("   - 验证集2: TCGA-BRCA单独队列\n")
cat("   - 验证集3: 使用MC3的不同突变calling集\n\n")

# ============================================================================
# Recommended approach
# ============================================================================

cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
cat("推荐验证方案（优先级排序）:\n")
cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

cat("【方案A】快速可行方案 (推荐)\n")
cat("├── 使用TCGA内部交叉验证\n")
cat("├── 时间: 半天\n")
cat("├── 数据: 已有\n")
cat("└── 成功率: 100%\n\n")

cat("【方案B】cBioPortal验证\n")
cat("├── 下载MSK-IMPACT卵巢癌数据\n")
cat("├── 时间: 1天\n")
cat("├── 数据: 需下载（约500MB）\n")
cat("└── 成功率: 90%\n\n")

cat("【方案C】ICGC完整验证\n")
cat("├── 下载ICGC卵巢癌数据\n")
cat("├── 时间: 2-3天\n")
cat("├── 数据: 需下载（约2GB）\n")
cat("└── 成功率: 80%\n\n")

cat("【方案D】文献数据验证\n")
cat("├── 从已发表论文提取数据\n")
cat("├── 时间: 3-5天\n")
cat("├── 数据: 分散\n")
cat("└── 成功率: 70%\n\n")

# ============================================================================
# Generate specific requirements
# ============================================================================

cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
cat("具体数据需求:\n")
cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

cat("如果您选择方案B或C，我需要您帮助下载:\n\n")

cat("【ICGC数据】(方案C)\n")
cat("1. 访问: https://dcc.icgc.org/releases/current/Projects/\n")
cat("2. 下载卵巢癌项目 (OV-AU 或 OV-US):\n")
cat("   - simple_somatic_mutation.aggregated.vcf.gz\n")
cat("   - donor.vcf.gz (临床数据)\n")
cat("   - 保存至: /Volumes/RESEARCHER4T/ICGC/\n\n")

cat("【cBioPortal数据】(方案B)\n")
cat("1. 访问: https://www.cbioportal.org/\n")
cat("2. 选择卵巢癌研究:\n")
cat("   - 'Ovarian Serous Cystadenocarcinoma (MSK-IMPACT)'\n")
cat("   - 下载: 突变数据和临床数据\n")
cat("   - 保存至: /Volumes/RESEARCHER4T/cBioPortal/\n\n")

cat("【GEO数据】(可选)\n")
cat("1. 访问: https://www.ncbi.nlm.nih.gov/geo/\n")
cat("2. 搜索: GSE9891 或 GSE32062\n")
cat("3. 下载系列矩阵文件\n")
cat("   - 保存至: /Volumes/RESEARCHER4T/GEO/\n\n")

# ============================================================================
# Approaches that can be executed immediately
# ============================================================================

cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
cat("立即可执行: 方案A (TCGA内部验证)\n")
cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

cat("我可以立即开始:\n\n")

cat("1. TCGA-OV队列独立验证\n")
cat("   - 提取卵巢癌特异性分析\n")
cat("   - 验证HRD-BRCA关联\n")
cat("   - 验证生存预后模型\n\n")

cat("2. TCGA-BRCA队列交叉验证\n")
cat("   - 乳腺癌队列复现实验\n")
cat("   - 比较不同癌种的发现一致性\n\n")

cat("3. 方法稳健性验证\n")
cat("   - Bootstrap重抽样验证\n")
cat("   - 敏感性分析\n")
cat("   - 结果稳定性检验\n\n")

cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
cat("您的选择:\n")
cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n\n")

cat("A. 立即开始方案A (TCGA内部验证) - 无需下载数据\n")
cat("B. 我将下载ICGC/cBioPortal数据，然后执行外部验证\n")
cat("C. 同时进行: 方案A + 指导我下载数据准备方案B/C\n")
cat("D. 其他想法\n\n")

cat("请告诉我您的决定！\n")

