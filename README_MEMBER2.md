# 组员 2 阶段交付 · 2026-12-17

本次交付包含已在 MATLAB R2022b Update 10 运行的基准电性等效源初版、物理测试、代理实验结果和论文方法稿。组员 2 负责公共圆环算子和 EFWA 基准模型。此阶段基于 main 的 4312473。代理实验训练误差约为 10.64%、14.53%、14.51%，5% 对照目标仍待达到。正式 COMSOL 数据尚未交付。

## 获取与复现

下载同目录 member2-stage1-2026-12-17.zip，解压到仓库根目录，按包内相对目录放置文件。zip 中的 README_MEMBER2.md 为同一份说明。公共接口复用仓库现有 src/exp2_improved_ees/internal/，需要保留该目录。

在仓库根目录启动 MATLAB。

~~~matlab
addpath('src/common','src/exp1_baseline_ees')
report = test_common_operators();
generate_mock_data();
run_exp1_baseline('smoke')
run_exp1_baseline('proxy')
% 组员 1 正式数据到位后执行
run_exp1_baseline('formal')
~~~

smoke 为 case1 两代短测试。proxy 完成三个工况五代实验。每次运行输出到独立 results/exp1_runs 目录。formal 输入使用 data/sub_case{1,2,3}_z-15.csv，成功后将模型和线圈表复制到 results/models，图表复制到 results/figures/exp1_baseline。同名结果已存在时停止复制，该次完整结果保存在 exp1_runs。当前包内已验证的代理结果位于 results/demo/exp1_baseline，正式目录仍待正式实验。

## 文件内容与接口

- src/common 的 5 个文件提供圆环接口、路径管理、误差指标、合成场生成与物理测试。底层磁场与合成场复用组长已有实现。
- src/exp1_baseline_ees 的 4 个文件为 EFWA、训练、预测和三工况实验入口。
- paper/sec_baseline_ees.md 包含理论、实现选择与代理阶段结果。
- results/demo/exp1_baseline 中包含三个工况的 MAT、线圈 CSV、逐代参数 CSV、PNG/PDF 和 summary.csv。

~~~matlab
model = train_baseline_ees(pts_xyz,B_meas,opts);
B_pred = predict_baseline_ees(model,query_xyz);
~~~

坐标和场值均为 N×3，长度 m、磁感应强度 T。模型包含统一交接字段，线圈表使用 loop_id,axis_type,center_x_m,center_y_m,center_z_m,radius_m,current_A。

默认 opts 字段为 case_id='custom'，rng_seed=2026，generations=5，iterations=60，current_limit=8000，B_true=[]。训练仅使用 z=-15 m，返回训练适应度最低的一代。请组员 4 同时加入 common 和 exp1_baseline_ees 两个目录后再接入。

## 已完成的验证

在已登录学校账号的 MATLAB R2022b Update 10 桌面运行两次，固定种子下三工况误差一致，模型保存、加载后预测一致，线圈 CSV 重新读取后的预测一致，图表导出成功。物理测试最大逐点积分相对误差约 1.413e-14，归一化散度最大约 1.726e-10。100 倍半径处的偶极近似误差在 45° 方向约 8.26e-5，在轴线约 1.50e-4。轴线以解析闭式值验证，该有限距离误差随观测方向变化。

|工况|第 1 代 RE (%)|第 3 代 RE (%)|第 5 代 RE (%)|
|---|---:|---:|---:|
|case1|24.54|12.03|10.64|
|case2|37.46|20.69|14.53|
|case3|34.30|19.84|14.51|

## 待完成与实现选择

1. 按原论文核验位置搜索和逐代增删环规则，改进代理数据拟合精度。
2. 用正式多平面 COMSOL 数据重跑并生成正式交接结果。
3. 与组员 3、4 最新分支进行 MATLAB 联调。两个模块 README 标注 R2024b，本机 R2022b 兼容性需要验证。
4. 完成论文实验分析和最终验收。

当前采用整数坐标轮扫、残差与候选核列归一化内积选新增环，以电流绝对值乘列范数估计贡献。第三代起最弱贡献小于最强贡献 1% 时先移除该环。默认 5 代、10 个烟花、36 的火花预算因子、6 个高斯候选、CPU 求解均为工程实现选择。原论文逐代决策包含人工先验判断，尚待进一步核验本实现与原文的对应关系。

本次包内数据来源为简化潜艇代理模型，模型内 data_source=proxy。正式数据、5% 精度验收和完整论文均待后续交付。运行耗时取决于机器环境。

## 参考资料

[陈功轩等，一种面向应用的电性等效源舰船磁场建模方法，物理学报 75(7), 070803 (2026)](https://doi.org/10.7498/aps.75.20251595)
