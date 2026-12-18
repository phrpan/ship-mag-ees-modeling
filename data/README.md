# 组员 1 正演数据交接说明

## 数据状态与用途

本目录包含 15 份 COMSOL 6.4 参数化三维薄壳正演模型生成的**简化代理几何模拟数据**，供组员 2、组长、组员 3、组员 4 进行接口联调和算法评测。它不是官方 COMSOL BeTSSi 几何真值；论文、图表与算法记录必须注明“简化代理模型模拟数据”或 `comsol_proxy_simulation`。

模型主体为以原点为中心、半轴 `(16, 2.5, 2.5) m` 的椭球，围壳用长方体近似。壳厚 `0.05 m`、相对磁导率 `700`。空气域、边界及网格验证边界见 [`geometry_note.md`](../comsol/forward_submarine/geometry_note.md)。

## 文件、工况及用途

三个背景场工况各含五个高度面，共 15 个文件：

| 工况 | 背景场 `[Bx, By, Bz]` (T) |
|---|---|
| case1 | `[0, 0, -5.0e-5]` |
| case2 | `[2.8e-5, 0, -2.3e-5]` |
| case3 | `[2.5e-5, 1.5e-5, -3.5e-5]` |

| 文件高度 | 用途 |
|---|---|
| `z-15` | 主建模面；组员 2、组长、组员 3 在各自 case 上训练 |
| `z-10` | 近场浅层外推 |
| `z-20`、`z-30` | 深层外推 |
| `z+15` | 艇体上方外推 |

文件名为 `sub_case<编号>_z<高度>.csv`，如 `sub_case1_z-15.csv`、`sub_case1_z+15.csv`。每个平面含 1681 点，`x,y=-40:2:40 m` 的 `41×41` 网格。额外的 `sub_surface_case1.csv` 是代理艇表面可视化采样，**不是标准平面文件，也不要用于模型训练**。

## CSV 契约

表头固定六列，文件中没有前置说明行：

```csv
x_m,y_m,z_m,Bx_T,By_T,Bz_T
```

- 坐标单位 m，磁感应强度单位 T。
- `Bx_T, By_T, Bz_T` 是 `mu0_const*mfnc.redH{x,y,z}`，即已扣除背景场的扰动场；严禁把背景场加回去。
- 标准平面文件不包含 `mu0_const` 列；模型需要时单独使用 `mu0=4*pi*1e-7`。

## MATLAB 读取示例

在仓库根目录读取 case1 主建模面：

```matlab
tbl = readtable(fullfile('data', 'sub_case1_z-15.csv'));
pts_xyz = [tbl.x_m, tbl.y_m, tbl.z_m];       % N×3，m
B_meas = [tbl.Bx_T, tbl.By_T, tbl.Bz_T];    % N×3，T
```

严格外推评测时，只用 `z=-15 m` 训练；测试高度的 CSV 保持不参与训练。抗噪评测按团队方案只对训练观测加噪，并固定 `rng(2026)`；测试参考数据保持干净。

## 重算与检查

安装 COMSOL LiveLink for MATLAB 后，从仓库根目录运行：

```matlab
comsolRoot = 'F:\Downloads\comsol\COMSOL64\Multiphysics';
addpath(fullfile(comsolRoot, 'mli'));
addpath(fullfile(pwd, 'comsol', 'forward_submarine'));
generate_simulated_dataset(comsolRoot, 1);
validate_simulated_dataset(fullfile(pwd, 'data'));
```

生成器会按三个工况求解并覆写 `data/` 中 15 份标准 CSV 和表面补充数据；参数 `1` 是本次通过收敛检查的最细网格档。生成信息写入 `generation_metrics.csv`，文件契约和粗采样诊断写入 `validation_metrics.csv`。CSV 清理工具已归位至 [`clean_comsol_csv.py`](../comsol/forward_submarine/clean_comsol_csv.py)。

可选的验证与制图命令：

```matlab
run_proxy_mesh_convergence(comsolRoot);
verify_spherical_shell_reference(comsolRoot);
plot_proxy_forward_results(fullfile(pwd, 'data'), 'sub', 'simulated');
```

COMSOL 脚本统一位于 [`comsol/forward_submarine/`](../comsol/forward_submarine/)；轻量模型为 [`submarine_forward_review_light.mph`](../comsol/forward_submarine/submarine_forward_review_light.mph)，打开后需重新划分网格和求解。

## 本次定量检查

- 空气盒边长为 `600 m`，坐标范围 `[-300,300] m`；约束背景场的外边界条件只选空气盒六个外表面。
- 六档网格自由度依次为 `85,191`、`147,175`、`241,691`、`361,578`、`523,409`、`748,001`。
- 最细两档在 case1、`z=-15 m` 平面的三分量相对 L2 变化为 **1.4184%**，`(0,0,-15 m)` 特征点变化为 **1.9491%**；均低于 3%。
- 最细档艇体表面最大单元尺寸 `0.35 m`；测量核心域 `[-45,45]×[-45,45]×[-35,20] m` 最大单元尺寸 `3 m`，中间区 `14 m`，远场区 `80 m`。
- 独立空心球壳解析基准六点最大相对误差 **3.0731%**（验收阈值 5%）。它只验证球壳算例中的约化场/屏蔽边界实现，不是艇体椭球壳精确解。
- 三个工况的局部 COMSOL 中心差分散度归一化 RMS 分别为 **0.7536%、0.6669%、0.7217%**；使用 `1 m` 差分步长、按 `2 m` 采样尺度归一化。
- 当前数据最大场矢量模约为 case1 `3.126 μT`、case2 `5.552 μT`、case3 `5.462 μT`，低于 `10 μT` 量级检查线。
- `validation_metrics.csv` 的平面粗采样有限差分散度约 `18.1%–22.0%`，因高度面间距不等且较粗，不等同于上述 COMSOL 局部中心差分指标，也不作为局部散度验收结论。

## 边界修正说明与限制

本轮将原 `120×100×100 m` 空气域扩为 `600×600×600 m`，并把外磁通密度条件限定到六个外表面；此前脚本把该条件施加到所有边界，可能与艇体屏蔽边界重叠。因此新旧 CSV 的差异同时包含**空气域扩展和边界选择修正**，不能仅归因于盒子尺寸。

对原 `proxy_exports/` 与当前 `data/` 的同坐标场值逐点比较后，修正场减旧场的平面平均偏移（先对每个平面 1681 点取平均，再对五个高度面取平均）为：

| 工况 | 分量 | 修正场减旧场的平均偏移 |
|---|---|---:|
| case1 | `Bz` | `-25.85 nT` |
| case2 | `Bx` | `+113.28 nT` |
| case3 | `Bx` | `+101.12 nT` |

逐平面对比见 [`boundary_correction_comparison.csv`](../comsol/forward_submarine/boundary_correction_comparison.csv)，可用 `compare_proxy_boundary_correction` 复算。这里的数值是**新旧场差值**，不是修正后场的剩余均值；差异还同时包含空气域扩大与边界选择修正。

网格收敛只说明当前代理模型在指定采样面上的数值网格敏感性受到控制；它不能消除代理几何与官方艇体之间的误差。球壳解析核验也不能代替艇体解析校核。请勿把本数据写成官方 BeTSSi 或官方 COMSOL 真值。
