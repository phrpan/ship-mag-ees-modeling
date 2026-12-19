# 磁偶极子阵列与均匀磁化旋转椭球混合等效源模块

本目录实现传统“空间点磁偶极子阵列 + 均匀磁化长旋转椭球体”混合磁性等效源建模、加密排布下的核矩阵奇异值病态坍塌机理剖析，以及普通最小二乘（OLS）、Tikhonov 双对数 L 曲线正则化与多目标粒子群优化（MOPSO）三种求解策略对比。

## 1. 标准训练与预测接口

输入输出全程采用国际单位制（坐标 `m`，磁感应强度 `T`，磁矩 `A·m²`）：

```matlab
addpath(fullfile('src', 'exp3_magnetic_dipole'));
opts = struct('solver', 'tikhonov', 'case_id', 'case1');
model  = train_magnetic_hybrid(pts_xyz, B_meas, opts);
B_pred = predict_magnetic_hybrid(model, query_xyz);
```

主要可选参数 `opts`：

| 字段名 | 默认值与物理含义 |
| :--- | :--- |
| `solver` | `'tikhonov'`，可选 `'ols'`、`'tikhonov'`、`'mopso'` |
| `ellipsoid_semiaxes_m` | `[16, 2.5]`（长旋转椭球长半轴与横向短半轴，单位 `m`） |
| `ellipsoid_center_m` | `[0, 0, 0]`（椭球中心坐标，单位 `m`） |
| `num_dipoles` | `5`（OLS 与 Tikhonov 在轴向区间内均匀布设的点偶极子数） |
| `lambda` | Tikhonov 正则化参数；留空时由双对数 L 曲线最大曲率拐点自动选定 |
| `mopso_count_range` | `[3, 9]`（MOPSO 混合维粒子联合优化偶极子数与非均匀轴向坐标） |
| `mopso_error_slack` | `0.15`（在 Pareto 档案最小拟合残差 `15%` 容差带内优选最低条件数构型） |
| `seed` | `2026`（使用独立随机流，不污染外部全局随机数状态） |

## 2. 病态机理扫描与三工况正式实验

从仓库根目录运行：

```matlab
addpath(fullfile('src', 'exp3_magnetic_dipole'));

% 1. 解析椭球退磁核（球极限退化、远场偶极一致、无旋无散性）与反演器单元测试
test_magnetic_hybrid();

% 2. 执行三工况奇异值坍塌扫描（Nd = 3..25）及 OLS / Tikhonov / MOPSO 对比实验
summary = run_exp3_magnetic('comsol');
```

输出文件分别归档至 `results/models/model_magnetic_{ols,tikhonov,mopso}_case*.mat`、`results/tables/exp3_magnetic/` 与 `results/figures/exp3_magnetic/`。
