# 改进型变投影电性等效源模块（VP-EES）

本目录实现本文提出的改进型变投影电性等效源建模方法（Variable-Projection Electrical Equivalent Source, **VP-EES**）及四级递进控制变量消融实验（`M0 -> M1 -> M2 -> M3`）。

## 核心方法特性

1. **变投影自适应岭阻尼闭式电流消元**：利用空间磁场对各环电流的严格线性可分离特性，通过经济型 SVD 一步求得条件全局最优电流向量 $\bm{Q}^*(\bm{\theta})$，将双层随机寻优降维至仅含连续几何参数的低维流形搜索，单次反演提速 `35.9 ~ 219.0` 倍；
2. **三维流线变半径与指挥台围壳垂向偏置包络**：建立贴合潜艇首尾锥度的旋转椭球流线包络 $R_{\mathrm{hull}}(u)$ 与围壳超高斯上包络 $Z_{\mathrm{top}}(u)$，消除首尾定半径圆环刺出船壳引发的近场外推多极伪影，并捕获围壳背侧垂向非对称磁矩；
3. **核矩阵条件数对数铰链软约束**：抑制连续实数域寻优中同向双环过度靠近导致的共线性大电流对冲，将核矩阵条件数锁定在良态区间（$\kappa_2 \in [22.1, 44.4]$）。

## 目录文件说明

- `train_improved_vpees.m`：标准训练接口 `model = train_improved_vpees(pts_xyz, B_meas, opts)`（支持无先验自动拓扑定阶与 `M0 ~ M3` 四级消融模式切换）。
- `predict_improved_vpees.m`：标准空间磁场外推预测接口 `B_pred = predict_improved_vpees(model, query_xyz)`。
- `run_exp2_ablation.m`：三工况五平面四级递进消融实验总控脚本（输出 `results/tables/ablation_vpees.csv/.md`、`results/models/*improved_vpees*`）。
- `plot_exp2_ablation_figures.m`：生成四组双格式（`.pdf` 矢量图 + `300 dpi .png`）消融分析图集。
- `test_stage1_operators.m` / `verify_stage2_vpees.m`：闭式完全椭圆积分算子物理定律（数值求积一致性、远场偶极退化、$\nabla\cdot\bm{B}=0$）与求解器接口回归验证脚本。
- `internal/`：椭圆积分正向核、三维艇体包络解码、变投影批量估值、自动拓扑定阶与连续增强烟花算法（cEFWA）底层子程序。

## 运行方法

在仓库根目录启动 MATLAB 执行：

```matlab
addpath('src/common', 'src/exp2_improved_ees');

% 1. 算子物理校核与求解器回归自检
test_stage1_operators();
verify_stage2_vpees();

% 2. 执行三工况四级递进消融实验并导出模型与图表
ablation_report = run_exp2_ablation(true);
```
