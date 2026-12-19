# 等效通电圆环阵列的三维有限元物理场回代（COMSOL `mf`）

本目录实现反演等效通电圆环阵列在 COMSOL Multiphysics AC/DC 模块三维稳态传导电流磁场接口（`mf`）中的自动建模、右手极性校核、局部网格收敛检验与三方交叉误差评估。

## 1. 线圈参数表输入规范

回代脚本直接读取电性等效源模型导出的标准七列物理线圈参数表（如 `results/models/coils_improved_vpees_case1.csv` 与 `results/models/coils_baseline_ees_case1.csv`）：

```csv
loop_id,axis_type,center_x_m,center_y_m,center_z_m,radius_m,current_A
```

其中 `axis_type ∈ {X, Y, Z}`，正电流 `current_A > 0` 的环绕方向与对应正坐标轴严格遵循右手螺旋定则。目录中附带的 [`coils_paper_table1_case1_gen4.csv`](./coils_paper_table1_case1_gen4.csv) 为文献基准（陈功轩等，《物理学报》2026, 75: 070803）表 1 第 4 代五环参数，供算子极性与单元测试校核使用。

## 2. LiveLink for MATLAB 批处理回代流程

在启动 COMSOL Multiphysics LiveLink for MATLAB 服务后，从仓库根目录运行：

```matlab
comsolRoot = 'C:/Program Files/COMSOL/COMSOL64/Multiphysics'; % 替换为本地 COMSOL 安装路径
addpath(fullfile(comsolRoot, 'mli'));
mphstart;

addpath(fullfile(pwd, 'comsol', 'backcheck_coils'));
outputs = run_coil_backcheck_batch();
```

批处理脚本自动执行以下全套验证并将结果写入 `results/backcheck/`：
1. **三维参数曲线与分区球域构建**（`build_coil_backcheck.m`）：在半径 `300 m` 的自由空间外球（外边界磁绝缘、零背景场）内划分半径 `80 m` 的近场加密球域，按空间参数方程生成三维闭合圆环并施加闭合边电流 `Ie` 与 `min(R_j)/4` 局部边网格加密；
2. **单环单位电流右手极性自检**：逐环通入 `+1 A` 测试电流，校核有限元轴向场与毕奥-萨伐尔解析解内积符号，输出 `coil_backcheck_edge_signs_case1.csv`；
3. **局部网格收敛性检验**：对比近场核心区 `12 m -> 8 m` 细化前后的五平面相对变化（最细档 VP-EES 回代模型 `1,535,578` 自由度，五平面相邻网格变化 `< 2.76%`），输出 `coil_backcheck_mesh_convergence.csv`；
4. **三方交叉对比与出图**（`compare_coil_backcheck.m`）：对 `z ∈ {-15, -10, -20, -30, +15} m` 五个平面同步量化“三维有限元线圈场 vs. 完全椭圆积分解析场”、“解析积分场 vs. 潜艇薄壳扰动场真值”、“三维有限元线圈场 vs. 潜艇薄壳扰动场真值”三组误差，导出 `coil_backcheck_metrics_*.csv` 与 `coil_backcheck_<method>_case1.pdf/.png`；
5. **轻量模型归档校验**（`verify_clean_coil_model.m`）：自动导出清除网格与解后的轻量模型 [`ees_coil_backcheck_clean.mph`](./ees_coil_backcheck_clean.mph)（`< 5 MB`）。

若本地已有导出的 `results/backcheck/fields/coil_*.csv` 场切片，无需启动 COMSOL 即可直接在纯 MATLAB 中复算三方误差与对比图：

```matlab
addpath('comsol/backcheck_coils', 'src/exp4_cross_eval');
coilCsv = fullfile('results', 'models', 'coils_improved_vpees_case1.csv');
metrics = compare_coil_backcheck("case1", "improved_vpees", CoilCsv=coilCsv);
```
