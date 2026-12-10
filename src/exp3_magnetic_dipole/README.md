# 磁偶极子与旋转椭球混合模型

本模块使用 MATLAB R2024b 的基础功能。输入测点坐标的单位为 m，磁感应强度为 T，模型中总磁矩为 A·m²。矩阵每一块包含全部测点的同一分量，行序为 `[Bx(:); By(:); Bz(:)]`。列依次对应每个点偶极子的三轴磁矩，最后三列对应均匀磁化椭球的总磁矩。椭球长轴沿 X，坐标统一采用全组接口约定。

## 与横向评测对接

```matlab
addpath(fullfile('src','exp3_magnetic_dipole'));
opts = struct('solver','tikhonov','case_id','case1');
model = train_magnetic_hybrid(pts_xyz, B_meas, opts);
B_pred = predict_magnetic_hybrid(model, query_xyz);
```

训练坐标与训练场值均为 N×3。预测坐标与返回场值均为 K×3。预测点必须位于椭球外，且不能与点偶极子重合。训练与预测可独立调用，无需运行本模块的实验总程序。训练返回项目交接规范的 `method_name`、`case_id`、`runtime_sec`、`cond_num`、`singular_values`、`train_RE`、`iter_history` 和 `params`。

| 选项 | 默认值与含义 |
| --- | --- |
| `solver` | `tikhonov`。可选 `ols`、`tikhonov`、`mopso`。 |
| `case_id` | `unspecified`。正式实验由入口按 `case1`–`case3` 设置。 |
| `ellipsoid_semiaxes_m` | `[16,2.5]`，分别为长半轴、横向短半轴。 |
| `ellipsoid_center_m` | `[0,0,0]`。 |
| `num_dipoles` | `5`。OLS 和 Tikhonov 在给定区间均匀布点。 |
| `dipole_centers_m` | 可为 OLS/Tikhonov 直接指定 N×3 源坐标，覆盖均匀布局。 |
| `dipole_bounds_m` | 椭球中心的 X 坐标加上 ±0.8 倍长半轴。 |
| `lambda` | Tikhonov 正则化参数。留空时使用 L 曲线，退化情形用广义交叉验证。 |
| `mopso_count_range` | `[3,9]`。MOPSO 搜索偶极子数及轴向坐标。病态扫描单独覆盖 3–25 个偶极子。 |
| `mopso_swarm_size` / `mopso_iterations` / `mopso_archive_size` | `24` / `24` / `48`。 |
| `mopso_error_slack` | `0.15`。在档案最小建模误差的 15% 相对容差内选条件数最低的模型。 |
| `seed` | `2026`。MOPSO 使用独立随机流，共用脚本的全局随机状态不受影响。 |

OLS 用 SVD 计算数值秩和最小范数解。条件数由未正则化的核矩阵计算，数值秩不足时记录为 `Inf`。Tikhonov 的目标函数为 `norm(F*m-B)^2 + lambda^2*norm(m)^2`，训练误差按三分量合并后的相对 L2 误差报告，CSV 以比例存储。

## 运行实验

在仓库根目录运行下列命令。

```matlab
addpath(fullfile('src','exp3_magnetic_dipole'));
test_magnetic_hybrid;
summary = run_exp3_magnetic('synthetic');
```

合成实验使用固定数学场与 `2026` 随机种子。训练面每个场分量叠加 ±1 nT 的均匀噪声，验证面始终用无噪场计算误差。模型、表格、原始 MAT 和 MATLAB 导出的 PDF、PNG、FIG 保存到 `results/exp3_magnetic_synthetic/`。此目录用于本地回归与交接核验。

组员 1 完成数据交接后运行正式实验。

```matlab
summary = run_exp3_magnetic('comsol');
```

正式入口按全组命名规则检查 3 个工况的 15 份 CSV、列名、有限数值和完整坐标网格。模型只在 `z=-15 m` 训练，其他平面留作验证。正式模型写入 `results/models/model_magnetic_{ols,tikhonov,mopso}_case*.mat`，每个文件保存变量 `model`。图、表分别写入 `results/figures/exp3_magnetic/` 与 `results/tables/exp3_magnetic/`。原始 MAT 保留输入参考场、所加噪声、奇异谱、各求解器模型和汇总指标。训练计时随机器环境而变。
