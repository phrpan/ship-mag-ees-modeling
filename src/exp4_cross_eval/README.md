# 组员 4｜横向评测运行说明

使用 MATLAB R2024b，从仓库根目录运行。本模块在 `z=-15 m` 重新训练各方法，然后统一评分与绘图。

| 模式 | 输入和模型 | 输出目录 |
| --- | --- | --- |
| `team` | 组员 1 的标准扰动场 CSV 与团队训练/预测函数 | `results/tables/`、`results/figures/exp4_cross_eval/` |
| `demo` | 合成场和五组最小二乘桩模型 | `results/demo/exp4/` |
| `integration` | 合成场和已有的团队训练/预测函数 | `results/integration/exp4/` |

## 快速验收

```matlab
addpath(fullfile(pwd,'src','exp4_cross_eval'))
test_exp4_workflow
```

验收包括 3 个工况、5 种方法、全部三组实验及 2,025 条记录，另有三轴圆环轴上闭式解、反向行序对齐、重复坐标拒绝，以及 5 个平面上已知缩放比的回代误差检验。曲线使用逐分量均匀噪声，5 个非零档各重复 5 次。同工况、同重复编号的各方法使用同一份噪声，零噪声档训练一次并复供实验 B。

## 正式运行与总入口集成

团队交付物齐备后，将以下两行放入根目录 `main_run_all.m` 的模型训练阶段之后。`repoRoot` 为该脚本所在的仓库根目录。

```matlab
addpath(fullfile(repoRoot,'src','exp4_cross_eval'))
crossEval = run_cross_evaluation(RepoRoot=repoRoot);
```

默认读取三个工况，每个工况包含 `z=-15/-10/-20/-30/+15 m` 的五份表，正高度文件名形如 `data/sub_case1_z+15.csv`。表头为 `x_m,y_m,z_m,Bx_T,By_T,Bz_T`，每张表应含完整 41 × 41 网格与扣除地磁背景的有限扰动磁感应强度。程序按坐标对齐记录，容许不同的 CSV 行顺序。

运行调用 `train_baseline_ees`、`train_improved_vpees`、`train_magnetic_hybrid` 及其相应预测函数。磁性混合模型以 OLS、Tikhonov 和 MOPSO 分别报告。`MethodOptions` 可以按方法 ID 提供训练选项。`Cases` 和 `Methods` 可缩小联调范围。例如仅接通 VP-EES 接口时可以运行：

```matlab
run_cross_evaluation(Mode="integration",Cases="case1",Methods="improved_vpees", ...
    NoiseRepeats=1,Plots=false)
```

`cross_eval_master_table.csv` 记录逐工况、逐方法、逐重复、逐深度结果。`RE` 与 `train_RRE` 为小数比例，矢量及分量误差使用 T。`train_fitness` 为训练残差平方和乘以 $10^{16}$，`train_sec` 与 `cond_num` 随被复用的训练模型记录。实验 C 同时报告全平面 `RE` 与排除 123 个训练点后的 `holdout_RE`。`cross_eval_three_line.tex` 提供可用 `booktabs` 排入正文的汇总表，各误差列单位为 %，其中实验 A 列为训练平面 10 nT 下的均值 ± 样本标准差。

每个工况输出抗噪曲线、跨平面及稀疏采样柱状图、训练面矢量对照和四个外推平面的共色标残差热力图，各有矢量 PDF 与 300 dpi PNG。正式结果以 `data_source=team` 标识。线圈有限元回代另见 [COMSOL 操作说明](../../comsol/backcheck_coils/README.md)。
