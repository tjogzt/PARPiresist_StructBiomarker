#!/bin/bash
# FoldX后台计算脚本 - BRCT domain

PROJECT_DIR="~/jcode/PARPiresist_StructBiomarker"
WORK_DIR="$PROJECT_DIR/results/foldx_brct_results"
LOG_FILE="$WORK_DIR/foldx_$(date +%Y%m%d_%H%M%S).log"

mkdir -p "$WORK_DIR"

echo "=== FoldX计算开始 ===" | tee "$LOG_FILE"
echo "时间: $(date)" | tee -a "$LOG_FILE"

# 复制PDB
cp "$PROJECT_DIR/data/foldx_structures/BRCA1_BRCT2_renumbered.pdb" "$WORK_DIR/BRCT2.pdb"

# 运行FoldX
cd "$WORK_DIR"

"$PROJECT_DIR/tools/foldx/foldx_20261231" \
  --command=BuildModel \
  --pdb=BRCT2.pdb \
  --mutant-file="../../data/processed/foldx_brct_domain.txt" \
  --numberOfRuns=5 \
  --out-pdb=false \
  2>&1 | tee -a "$LOG_FILE"

echo "" | tee -a "$LOG_FILE"
echo "=== 计算完成 ===" | tee -a "$LOG_FILE"
echo "时间: $(date)" | tee -a "$LOG_FILE"

# 检查结果
if [ -f "Average_BRCT2.fxout" ]; then
    echo "" | tee -a "$LOG_FILE"
    echo "结果预览:" | tee -a "$LOG_FILE"
    head -20 Average_BRCT2.fxout | tee -a "$LOG_FILE"
fi

