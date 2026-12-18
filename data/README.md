# 组员 1 正演数据交接说明

## 数据状态

本目录的 15 份 `sub_case*_z*.csv` 是 **COMSOL 6.4 简化代理艇体模型**在最细自动网格设置下生成的模拟数据，可供组员 2、组长、组员 3、组员 4 联调和算法评测。

它们不是官方 COMSOL BeTSSi 几何的真值数据。艇体以椭球主壳和长方体围壳近似；不要在论文或结果中将它们标为官方模型数据。代理模型结构和限制见 [`geometry_note.md`](../comsol/forward_submarine/geometry_note.md)。

## 文件用途

每种背景场工况有五个高度面，共 15 个 CSV：

| 工况 | 背景场 `[Bx, By, Bz]` (T) |
|---|---|
| case1 | `[0, 0, -5.0e-5]` |
| case2 | `[2.8e-5, 0, -2.3e-5]` |
| case3 | `[2.5e-5, 1.5e-5, -3.5e-5]` |

| 文件高度 | 用途 |
|---|---|
| `z-15` | **主建模面**：组员 2、组长和组员 3 训练反演模型；每个 case 使用对应的 `sub_case*_z-15.csv` |
| `z-10` | 近场浅层外推评测 |
| `z-20`、`z-30` | 深层外推评测 |
| `z+15` | 艇体上方外推评测 |

文件名为 `sub_case<编号>_z<高度>.csv`，例如 `sub_case1_z-15.csv`。每个文件含 1681 行采样值，对应 `x,y=-40:2:40 m` 的 41×41 规则网格。

此外，生成脚本会为 case1 输出一个独立的 `sub_surface_case1.csv`，在简化椭球主壳表面采样并附带切向扰动场模。该表用于表面场可视化，**不是标准六列平面数据，也不应作为训练输入**。

## CSV 契约

表头固定为六列，文件中没有说明行：

```csv
x_m,y_m,z_m,Bx_T,By_T,Bz_T
```

- 坐标单位为 m，三分量扰动磁感应强度单位为 T。
- `Bx_T, By_T, Bz_T` 是 `mu0_const*mfnc.redH{x,y,z}`，**已扣除背景地磁场**；严禁把背景场加回去。
- 按仓库交接契约，CSV 不增加 `mu0_const` 列。

## MATLAB 读取示例

从仓库根目录读取 case1 主建模面：

```matlab
tbl = readtable(fullfile('data', 'sub_case1_z-15.csv'));
pts_xyz = [tbl.x_m, tbl.y_m, tbl.z_m];       % N×3，m
B_meas = [tbl.Bx_T, tbl.By_T, tbl.Bz_T];    % N×3，T
```

选择其他工况或测试面时，替换文件名中的 case 编号或 z 高度即可。

## 复现命令

在安装了 COMSOL LiveLink for MATLAB 的 MATLAB 中，从仓库根目录运行：

```matlab
comsolRoot = 'F:\Downloads\comsol\COMSOL64\Multiphysics';
addpath(fullfile(comsolRoot, 'mli'));
addpath(fullfile(pwd, 'comsol', 'forward_submarine'));
generate_simulated_dataset(comsolRoot, 1);
validate_simulated_dataset(fullfile(pwd, 'data'));
```

如 COMSOL 安装位置不同，替换 `comsolRoot`。生成脚本会启动 COMSOL Server，按三个工况求解并覆写本目录中的 15 个 CSV；自动网格设置 `1` 是本次通过收敛阈值检查的最细档。生成耗时和局部散度指标写入 `generation_metrics.csv`，CSV 格式/网格及其他诊断写入 `validation_metrics.csv`。

额外验证命令：

```matlab
run_proxy_mesh_convergence(comsolRoot);
verify_spherical_shell_reference(comsolRoot);
plot_proxy_forward_results(fullfile(pwd, 'data'), 'sub', 'simulated');
```

网格数据在 [`proxy_mesh_convergence.csv`](../comsol/forward_submarine/proxy_mesh_convergence.csv)，球形空心壳解析参考结果在 [`spherical_shell_analytic_check.csv`](../comsol/forward_submarine/spherical_shell_analytic_check.csv)。球形解析解用于校验求解器和磁屏蔽边界实现，**不等同于艇体椭球壳精确解**。

## 本次量化检查

- 五档网格自由度约为 1,704、7,672、48,037、465,600、2,243,885。
- 最细两档在 case1 的 `z=-15 m` 整平面三分量向量场相对变化为 **1.71%**；`(0,0,-15 m)` 特征点相对变化为 **2.46%**。生成脚本要求这两个指标均低于 3%。
- 独立球形空心壳解析参考的六个采样点最大相对误差为 **3.52%**；该误差是球形验证算例的结果，不应挪用为艇体几何误差。
- 三个背景场工况数据的最大场矢量模约为 `3.09–5.47 μT`，与脚本直接导出约化场一致。
- 局部散度质检是在四个艇外点以 0.1 m 中心差分计算，并以 2 m 采样尺度归一化；本次 RMS 为 case1 `4.60%`、case2 `5.82%`、case3 `6.41%`，生成脚本的阈值为 10%。
- `validation_metrics.csv` 中的稀疏平面有限差分和单偶极留出误差是几何/采样诊断；它们不替代上述局部 COMSOL 散度检查与球形解析基准。简化艇体的单偶极留出误差较大，说明不应把整艇场当成单个偶极子。

## 限制

本数据的网格误差已按上述阈值控制，但代理艇体几何和材料等效方式不同于官方 BeTSSi 模型；网格收敛和球形壳解析基准不能消除这种几何建模误差。用于课程论文时必须保留“简化代理模型”标注，并避免声称这些 CSV 是官方真值。
