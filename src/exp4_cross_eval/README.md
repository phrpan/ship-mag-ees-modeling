# 多维工程极限工况横向评测模块

本目录将五种代表性等效源模型——**Baseline EES (EFWA)**、**Improved VP-EES**、**Magnetic OLS**、**Magnetic Tikhonov** 与 **Magnetic MOPSO**——置于统一基准与固定随机种子（`rng(2026)`）下，系统评估三类严苛工程场景：

1. **实验 A（强噪干扰稳健性）**：在 `z = -15 m` 主建模面三分量独立叠加峰值 $\eta \in \{0, 0.5, 1, 2, 5, 10\}\text{ nT}$ 均匀随机测量噪声，每个非零噪声档执行 5 次独立蒙特卡洛重复反演；
2. **实验 B（跨深度与高空四平面双向外推）**：仅由 `z = -15 m` 单平面无噪观测训练，向近场浅层 `z = -10 m`、深水远场 `z = -20, -30 m` 及跨指挥台围壳上方航空磁探面 `z = +15 m` 进行双向空间延拓；
3. **实验 C（消磁站三航迹稀疏采样泛化）**：仅采集 `z = -15 m` 平面上 `y ∈ {-10, 0, +10} m` 三条纵向传感器测线共 `123` 个观测点（占全平面 `1681` 点的 `7.32%`），反演重构全平面及 `1558` 个未见留出点磁场。

## 运行方法

在仓库根目录启动 MATLAB 执行：

```matlab
addpath('src/common', 'src/exp1_baseline_ees', 'src/exp2_improved_ees', ...
        'src/exp3_magnetic_dipole', 'src/exp4_cross_eval');

% 1. 快速工作流与坐标配准/回代误差单元测试
test_exp4_workflow();

% 2. 执行全量 3 工况 × 5 模型 × 三大实验（共 2,025 组评测记录）并导出总表与图集
crossEval = run_cross_evaluation(Mode="team", Plots=true);
```

核心评测产物：
- `results/tables/cross_eval_master_table.csv`：全量 2,025 条逐工况、逐模型、逐噪声重复、逐高度平面指标明细；
- `results/tables/cross_eval_three_line.tex`：横向评测 LaTeX 三线汇总表；
- `results/figures/exp4_cross_eval/`：各工况抗噪退化曲线、四平面外推与三航迹稀疏柱状图、三维矢量场与统一色标外推残差热力图（`.pdf` + `.png`）。
