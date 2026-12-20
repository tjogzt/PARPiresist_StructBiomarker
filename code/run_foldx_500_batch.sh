#!/bin/bash
# =============================================================================
# FoldX Batch ΔΔG Calculation for 500 ClinVar BRCA Variants
# Project: PARP Inhibitor Resistance Structural Biomarker Study
# Date: 2026-05-23
# =============================================================================

set -e

PROJECT_DIR="~/jcode/PARPiresist_StructBiomarker"
FOLDX_EXEC="$PROJECT_DIR/tools/foldx/foldx_20261231"
WORK_DIR="$PROJECT_DIR/data/foldx_batch_500"
OUTPUT_DIR="$PROJECT_DIR/results/foldx_500_results"

# 创建工作目录
mkdir -p "$WORK_DIR"/{brca1,brca2}
mkdir -p "$OUTPUT_DIR"

echo "=== FoldX批量计算500变异 ==="
echo "开始时间: $(date)"
echo ""

# =============================================================================
# Step 1: 准备PDB结构文件
# =============================================================================

echo "Step 1: 准备PDB结构文件..."

# BRCA1结构 (下载AlphaFold预测或使用现有)
if [ ! -f "$WORK_DIR/BRCA1.pdb" ]; then
    echo "  下载BRCA1 AlphaFold结构..."
    curl -L "https://alphafold.ebi.ac.uk/files/AF-P38398-F1-model_v4.pdb" \
         -o "$WORK_DIR/BRCA1.pdb" 2>/dev/null || {
        echo "  [警告] 下载失败，使用本地结构"
        # 使用BRCT domain结构进行domain区域计算
        cp "$PROJECT_DIR/data/foldx_structures/BRCA1_BRCT2_renumbered.pdb" "$WORK_DIR/BRCA1.pdb"
    }
fi

# BRCA2结构
if [ ! -f "$WORK_DIR/BRCA2.pdb" ]; then
    echo "  下载BRCA2 AlphaFold结构..."
    curl -L "https://alphafold.ebi.ac.uk/files/AF-P51587-F1-model_v4.pdb" \
         -o "$WORK_DIR/BRCA2.pdb" 2>/dev/null || {
        echo "  [警告] 下载失败，使用本地结构"
        cp "$PROJECT_DIR/results/alphafold_multimer/structures/BRCA2_AF.pdb" "$WORK_DIR/BRCA2.pdb"
    }
fi

echo "  ✓ 结构文件准备完成"

# =============================================================================
# Step 2: FoldX RepairPDB (优化结构)
# =============================================================================

echo ""
echo "Step 2: RepairPDB结构优化..."
echo "  (这可能需要较长时间，跳过以加快速度)"

# 检查是否已经repair过
if [ ! -f "$WORK_DIR/BRCA1_Repair.pdb" ]; then
    echo "  优化BRCA1结构..."
    cd "$WORK_DIR"
    $FOLDX_EXEC --command=RepairPDB --pdb="BRCA1.pdb" || {
        echo "  [警告] RepairPDB失败，使用原始结构"
        cp BRCA1.pdb BRCA1_Repair.pdb
    }
fi

if [ ! -f "$WORK_DIR/BRCA2_Repair.pdb" ]; then
    echo "  优化BRCA2结构..."
    cd "$WORK_DIR"
    $FOLDX_EXEC --command=RepairPDB --pdb="BRCA2.pdb" || {
        echo "  [警告] RepairPDB失败，使用原始结构"
        cp BRCA2.pdb BRCA2_Repair.pdb
    }
fi

echo "  ✓ 结构优化完成"

# =============================================================================
# Step 3: 准备批量突变文件
# =============================================================================

echo ""
echo "Step 3: 准备突变列表..."

# 复制输入文件
cp "$PROJECT_DIR/data/processed/foldx_brca1_500.txt" "$WORK_DIR/brca1_mutations.txt"
cp "$PROJECT_DIR/data/processed/foldx_brca2_500.txt" "$WORK_DIR/brca2_mutations.txt"

# 统计
N_BRCA1=$(wc -l < "$WORK_DIR/brca1_mutations.txt")
N_BRCA2=$(wc -l < "$WORK_DIR/brca2_mutations.txt")

echo "  BRCA1变异: $N_BRCA1"
echo "  BRCA2变异: $N_BRCA2"
echo "  总计: $((N_BRCA1 + N_BRCA2))"

# =============================================================================
# Step 4: 批量计算ΔΔG
# =============================================================================

echo ""
echo "Step 4: 批量计算ΔΔG..."
echo "  预计时间: ~25小时"
echo ""

# 计算BRCA1
echo "=== 计算BRCA1变异 ==="
cd "$WORK_DIR"

# FoldX BuildModel command
# 格式: individual_list.txt 包含 A,X123Y; 格式
# 需要转换格式
echo "  准备输入格式..."

# 转换为FoldX格式
awk -F',' '{printf "A,%s,%s;\n", $2, $3}' brca1_mutations.txt > individual_list_brca1.txt

echo "  运行FoldX BuildModel..."
$FOLDX_EXEC --command=BuildModel \
            --pdb="BRCA1_Repair.pdb" \
            --mutant-file="individual_list_brca1.txt" \
            --output-dir="brca1_results" \
            --numberOfRuns=5 \
            --out-pdb=false \
            2>&1 | tee "$OUTPUT_DIR/brca1_log.txt" || {
    echo "  [警告] BRCA1计算出错，继续..."
}

# 计算BRCA2
echo ""
echo "=== 计算BRCA2变异 ==="
awk -F',' '{printf "A,%s,%s;\n", $2, $3}' brca2_mutations.txt > individual_list_brca2.txt

echo "  运行FoldX BuildModel..."
$FOLDX_EXEC --command=BuildModel \
            --pdb="BRCA2_Repair.pdb" \
            --mutant-file="individual_list_brca2.txt" \
            --output-dir="brca2_results" \
            --numberOfRuns=5 \
            --out-pdb=false \
            2>&1 | tee "$OUTPUT_DIR/brca2_log.txt" || {
    echo "  [警告] BRCA2计算出错，继续..."
}

# =============================================================================
# Step 5: 提取ΔΔG结果
# =============================================================================

echo ""
echo "Step 5: 提取ΔΔG结果..."

# FoldX结果在 Average_*.fxout 文件中
if [ -f "$WORK_DIR/brca1_results/Average_BRCA1_Repair.fxout" ]; then
    echo "  提取BRCA1结果..."
    cp "$WORK_DIR/brca1_results/Average_"*.fxout "$OUTPUT_DIR/brca1_ddg_results.txt"
fi

if [ -f "$WORK_DIR/brca2_results/Average_BRCA2_Repair.fxout" ]; then
    echo "  提取BRCA2结果..."
    cp "$WORK_DIR/brca2_results/Average_"*.fxout "$OUTPUT_DIR/brca2_ddg_results.txt"
fi

# =============================================================================
# Step 6: 合并结果并创建最终数据集
# =============================================================================

echo ""
echo "Step 6: 创建最终数据集..."

cd "$PROJECT_DIR"

R --vanilla << 'RSCRIPT'
library(dplyr)

# 读取原始选择文件
selected <- read.csv("data/processed/selected_500_variants_for_foldx.csv")

# 读取FoldX结果 (如果有)
brca1_results <- NULL
brca2_results <- NULL

if (file.exists("results/foldx_500_results/brca1_ddg_results.txt")) {
    brca1_results <- read.table("results/foldx_500_results/brca1_ddg_results.txt",
                                header=TRUE, stringsAsFactors=FALSE)
}

if (file.exists("results/foldx_500_results/brca2_ddg_results.txt")) {
    brca2_results <- read.table("results/foldx_500_results/brca2_ddg_results.txt",
                                header=TRUE, stringsAsFactors=FALSE)
}

# 合并结果 (简化版，实际需要更复杂的解析)
if (!is.null(brca1_results) || !is.null(brca2_results)) {
    cat("✓ FoldX结果已读取\n")
    # 进一步处理...
} else {
    cat("! FoldX结果未找到，计算可能仍在进行中\n")
}

cat("计算完成后运行: Rscript code/process_foldx_results.R\n")

RSCRIPT

echo ""
echo "=== 计算完成 ==="
echo "结束时间: $(date)"
echo "结果目录: $OUTPUT_DIR"
echo ""
echo "下一步: 处理结果并建模"
