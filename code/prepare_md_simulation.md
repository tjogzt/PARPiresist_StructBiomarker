# MD模拟准备脚本

## 优先突变选择

基于Pan-Cancer和已有分析，选择以下突变进行MD模拟：

| 优先级 | 突变 | 基因 | 结构域 | ΔΔG预测 | Pan-Cancer频次 |
|--------|------|------|--------|---------|--------------|
| **P1** | W1837L | BRCA1 | BRCT2 | 5.36 | 已分析案例 |
| **P1** | C61G | BRCA1 | RING | 4.91 | 高致病性 |
| **P2** | T868I | BRCA2 | BRC | - | Pan-Cancer高频(2次) |
| **P2** | E832K | BRCA2 | BRC | - | Pan-Cancer高频(2次) |

## GROMACS模拟脚本

### 1. 系统准备

```bash
# 提取结构域
gmx select -s AF-P38398-F1-model_v6.pdb \
  -select "resid 1760 to 1855" \
  -o brct2_domain.pdb

# 引入突变
# 方法1: PyMOL
pymol -c "load brct2_domain.pdb; mutate 1837, LEU; save W1837L_mutant.pdb"

# 方法2: FoldX
foldx --command=BuildModel --pdb=brct2_domain.pdb \
  --mutant-file=W1837L.txt
```

### 2. 模拟参数文件 (md.mdp)

```
integrator  = md
dt          = 0.002
nsteps      = 100000000  ; 200 ns
nstxout     = 5000
nstvout     = 5000
nstenergy   = 5000
nstlog      = 5000
continuation    = no
constraint_algorithm = lincs
constraints     = h-bonds
lincs_iter      = 1
lincs_order     = 4
cutoff-scheme   = Verlet
ns_type         = grid
nstlist         = 10
rlist           = 1.2
vdwtype         = Cut-off
vdw-modifier    = Force-switch
rvdw-switch     = 1.0
rvdw            = 1.2
coulombtype     = PME
rcoulomb        = 1.2
tcoupl          = V-rescale
tc-grps         = Protein Non-Protein
tau_t           = 0.1 0.1
ref_t           = 310 310
pcoupl          = Parrinello-Rahman
pcoupltype      = isotropic
tau_p           = 2.0
ref_p           = 1.0
compressibility = 4.5e-5
refcoord_scaling = com
```

### 3. 运行脚本

```bash
#!/bin/bash
#SBATCH --job-name=BRCA_MD
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --ntasks=8
#SBATCH --time=72:00:00
#SBATCH --output=md_%j.out

module load gromacs/2023

# 准备拓扑
gmx pdb2gmx -f brct2_wt.pdb -o processed.gro \
  -water spce -ff amber99sb-ildn

# 定义盒子
gmx editconf -f processed.gro -o boxed.gro \
  -c -d 1.2 -bt cubic

# 溶剂化
gmx solvate -cp boxed.gro -cs spc216.gro -o solvated.gro

# 添加离子
gmx grompp -f ions.mdp -c solvated.gro -p topol.top -o ions.tpr
gmx genion -s ions.tpr -o solv_ions.gro -p topol.top \
  -pname NA -nname CL -neutral -conc 0.150

# 能量最小化
gmx grompp -f minim.mdp -c solv_ions.gro -p topol.top -o em.tpr
gmx mdrun -deffnm em

# 平衡（NVT）
gmx grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -o nvt.tpr
gmx mdrun -deffnm nvt

# 平衡（NPT）
gmx grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt \
  -p topol.top -o npt.tpr
gmx mdrun -deffnm npt

# 生产运行
gmx grompp -f md.mdp -c npt.gro -t npt.cpt -p topol.top -o md.tpr
gmx mdrun -deffnm md -nb gpu
```

## 资源需求

| 项目 | 规格 | 成本 |
|------|------|------|
| **GPU** | NVIDIA A100/V100 | $1-2/h |
| **总时长** | 200ns × 6系统 × 3重复 | ~500 GPU小时 |
| **预估成本** | 云平台 | $800-1500 |

## 替代方案

1. **本地GPU**: 如有，免费
2. **超算中心**: 申请队列时间（免费或低成本）
3. **简化方案**: 仅100ns + 1次重复（$300-500）

## 下一步

1. [ ] 检查GPU可用性
2. [ ] 准备结构文件
3. [ ] 运行测试模拟（10ns）
4. [ ] 完整模拟（200ns）

