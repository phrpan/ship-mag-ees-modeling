# 铁磁潜艇三维薄壳约化场有限元标准数据集

本目录存放由 COMSOL Multiphysics `mfnc`（无电流静磁场，约化磁标势格式）生成的潜艇三维薄壳感应扰动磁场标准基准数据集，统一采用国际单位制（SI）。

## 1. 物理模型与空间采样约定

- **艇体几何与磁屏蔽薄壳**：主耐压壳为以原点 `(0, 0, 0)` 为中心、半轴 `(16, 2.5, 2.5) m` 的长旋转椭球；背部指挥台围壳位于底角 `(-2, -0.8, 2.2) m`、尺寸 `(4.0, 1.6, 2.0) m`（顶高 `z = +4.2 m`）；壳体等效厚度 `d_s = 0.05 m`，相对磁导率 `mu_r = 700`。
- **外部截断域与最细网格**：外部自由空间截断域为 `600 × 600 × 600 m`（`[-300, 300]^3 m`），采用三层嵌套局部加密四面体网格（最细 P1 档：船壳表面单元上限 `0.35 m`、核心测量区 `3.0 m`，共 `748,001` 自由度，平面相对收敛变化率 `1.42%`，同心铁磁球壳解析校核最大误差 `3.07%`）。详见 [`../comsol/forward_submarine/geometry_note.md`](../comsol/forward_submarine/geometry_note.md)。

## 2. 地磁工况与平面文件说明

数据集包含 3 种典型背景地磁场工况 × 5 个空间水平采样面，共 15 份标准平面数据文件 `sub_case<1..3>_z<高度>.csv`：

| 工况标识 | 地磁场景 | 背景地磁场 `[Bx, By, Bz]` (T) | 扰动场峰值 `|B|` (μT) |
| :--- | :--- | :--- | :---: |
| `case1` | 极地纯垂直场 | `[0, 0, -5.0e-5]` | `3.126` |
| `case2` | 低纬斜交场 | `[2.8e-5, 0, -2.3e-5]` | `5.552` |
| `case3` | 三轴斜航向场 | `[2.5e-5, 1.5e-5, -3.5e-5]` | `5.462` |

| 采样高度标识 | 空间位置 | 实验用途 |
| :--- | :--- | :--- |
| `z-15` | `z = -15 m` | 主建模训练平面（`x, y ∈ [-40, 40] m`，步长 `2 m`，`41 × 41 = 1681` 点） |
| `z-10` | `z = -10 m` | 近场浅层向内延拓测试平面 |
| `z-20`, `z-30` | `z = -20 m, -30 m` | 深层远场向外延拓测试平面 |
| `z+15` | `z = +15 m` | 跨指挥台围壳上方航空磁探非对称外推测试平面 |

补充文件说明：
- `sub_surface_case1.csv`：工况 1 铁磁船壳表面切向磁感应强度分布采样（仅用于三维可视化，不参与等效源反演训练）。
- `generation_metrics.csv` / `validation_metrics.csv`：三维有限元求解自由度、耗时、局部中心差分散度（归一化 RMS `0.67% ~ 0.75%`）与数据完整性校验记录。

## 3. CSV 字段规范与读取方式

所有标准平面文件均为无注释行的纯六列 CSV 表头：

```csv
x_m,y_m,z_m,Bx_T,By_T,Bz_T
```

- 坐标单位为 `m`，磁感应强度单位为 `T`。
- `Bx_T, By_T, Bz_T` 存储扣除均匀背景地磁场后的纯扰动磁感应强度 `mu0_const * mfnc.redH{x,y,z}`。

MATLAB 读取示例：

```matlab
tbl = readtable(fullfile('data', 'sub_case1_z-15.csv'));
pts_xyz = [tbl.x_m, tbl.y_m, tbl.z_m];    % 1681 x 3 (m)
B_meas  = [tbl.Bx_T, tbl.By_T, tbl.Bz_T]; % 1681 x 3 (T)
```

## 4. 有限元正演重算方法（可选）

在安装 COMSOL Multiphysics LiveLink for MATLAB 的环境中，可从仓库根目录重算全部标准数据与网格/球壳校核表：

```matlab
comsolRoot = 'C:/Program Files/COMSOL/COMSOL64/Multiphysics'; % 替换为本地 COMSOL 安装目录
addpath(fullfile(comsolRoot, 'mli'));
addpath(fullfile(pwd, 'comsol', 'forward_submarine'));

generate_simulated_dataset(comsolRoot, 1);
validate_simulated_dataset(fullfile(pwd, 'data'));
run_proxy_mesh_convergence(comsolRoot);
verify_spherical_shell_reference(comsolRoot);
```
