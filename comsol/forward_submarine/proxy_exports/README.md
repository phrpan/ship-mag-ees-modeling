# 代理数据集说明

本目录包含早期运行生成的简化潜艇 **代理数据**，供接口联调和流程测试；它不是 COMSOL 官方 BeTSSi 模型的真值数据，也不保证与 `data/` 中最细网格版本完全相同。

## 文件与工况

共 15 个 CSV：3 种背景场工况 × 5 个采样平面。文件名格式为
`proxy_sub_case<工况编号>_z<高度(m)>.csv`，例如 `proxy_sub_case1_z-15.csv`。

- 工况 1：背景场 `[0, 0, -5.0e-5] T`
- 工况 2：背景场 `[2.8e-5, 0, -2.3e-5] T`
- 工况 3：背景场 `[2.5e-5, 1.5e-5, -3.5e-5] T`
- 平面高度：`z = -15, -10, -20, -30, +15 m`；其中 `z=-15 m` 是主建模面。
- 每个平面为 `x,y = -40:2:40 m` 的网格，共 41×41 = 1681 个采样点。

## 列定义

CSV 保持六列纯数据表头，不要在文件首部插入说明行：

| 列名 | 含义 | 单位 |
|---|---|---|
| `x_m`, `y_m`, `z_m` | 采样点坐标 | m |
| `Bx_T`, `By_T`, `Bz_T` | 扣除背景场后的扰动磁感应强度 | T |

三个 B 分量由 COMSOL 约化场 `mu0_const*mfnc.redH{x,y,z}` 导出，不含背景场总量；**不要把背景场加回去**。本数据遵循六列表头契约，因此没有额外的 `mu0_const` 列。

## MATLAB 读取示例

从仓库根目录读取主建模面，并准备模型接口所需的坐标与磁场矩阵：

```matlab
tbl = readtable(fullfile('comsol', 'forward_submarine', 'proxy_exports', ...
    'proxy_sub_case1_z-15.csv'));
pts_xyz = [tbl.x_m, tbl.y_m, tbl.z_m];       % N×3，m
B_meas = [tbl.Bx_T, tbl.By_T, tbl.Bz_T];    % N×3，T
```

改用其他工况或高度时，替换文件名中的 `case` 编号和 `z` 高度即可。

## 使用限制与生成脚本

代理几何是长轴半轴 16 m、横向半径 2.5 m 的椭球壳，并以简化块体近似围壳；它不是官方艇体几何。本目录的旧导出仅供开发和测试，不要复制到 `data/` 覆盖当前最细网格结果，更不可冒充官方真值或论文验收结果。当前组内交接用的模拟代理数据和精度检查说明见 [`data/README.md`](../../../data/README.md)。

生成入口为 [`build_submarine_reduced_field.m`](../build_submarine_reduced_field.m)，需在配置好 COMSOL LiveLink 的 MATLAB 环境中运行。

本目录 CSV 是 600 m 空气盒和外边界选区修正前生成的旧版代理结果；修正后的组内交接数据在仓库根目录 `data/`，请不要用此目录覆盖新数据。

对应的轻量 COMSOL 代理模型为 [`submarine_forward_review_light.mph`](../submarine_forward_review_light.mph)。该文件保留更新后的几何和物理场设置，但不包含网格或求解结果；在 COMSOL 中打开后需重新生成网格并求解。它同样不是官方 BeTSSi 模型。
