# 基准电性等效源建模模块（EFWA 分级演化复现）

本目录复现文献基准电性等效源方法（陈功轩等，《物理学报》2026, 75: 070803）：以固定半径 `R_0 = 2.5 m`、圆心约束于潜艇中轴线 `1 m` 整数网格 `x ∈ {-16, ..., 16} m`（`y = z = 0`）的三轴正交载流圆环为基元，采用“由简入繁逐代演化 + 坐标轮扫选位 + 内层增强型烟花算法（EFWA）迭代搜电流”的分级建模策略。

## 核心文件说明

- `train_baseline_ees.m`：基准电性等效源训练主接口 `model = train_baseline_ees(pts_xyz, B_meas, opts)`。
- `predict_baseline_ees.m`：任意空间坐标磁场预测接口 `B_pred = predict_baseline_ees(model, query_xyz)`。
- `efwa_optimizer.m`：带动态二次衰减最小爆炸振幅与增广正交 QR 行压缩加速的增强型烟花算法（EFWA）求解器。
- `run_exp1_baseline.m`：三工况完整演化实验与收敛轨迹可视化主脚本。

## 运行方法

在仓库根目录启动 MATLAB 执行：

```matlab
addpath('src/common', 'src/exp1_baseline_ees');

% 单工况快速冒烟验证
run_exp1_baseline('smoke');

% 三工况完整复现（输出至 results/models/ 与 results/figures/exp1_baseline/）
summary = run_exp1_baseline('formal', struct('generations', 8, 'iterations', 90));
```
