# COMSOL 6.3 通电圆环回代

回代使用 AC/DC 模块中的三维磁场 `mf` 和稳态研究。通电圆环以闭合线电流表示。候选场和艇体扰动场均输出笛卡尔三分量，单位为 T。

## 线圈输入

```text
loop_id,axis_type,center_x_m,center_y_m,center_z_m,radius_m,current_A
```

`axis_type` 为 `X`、`Y` 或 `Z`。正电流的右手法向沿对应正轴。附带的 [五环 CSV](coils_paper_table1_case1_gen4.csv) 来自陈功轩等的表 1 第 4 代，半径与圆心约定见该文第 4.1 节。团队反演使用 `results/models/coils_baseline_ees_<case>.csv` 或 `coils_improved_vpees_<case>.csv`。每次更换输入表后重新生成几何和核对方向。 [陈功轩等，物理学报 75(7)，070803 (2026)](https://doi.org/10.7498/aps.75.20251595)

## 使用 LiveLink for MATLAB

启动已连接 COMSOL Server 的 MATLAB，从仓库根目录执行以下命令。首次调试选用论文五环。脚本首先用逐环 +1 A 求解核对边电流方向，再施加有符号电流并对五个标准平面采样。仅在已通过图形界面核对每环箭头方向时传入 `EdgeSigns`。

```matlab
addpath(fullfile(pwd,'comsol','backcheck_coils'))
csv = fullfile('comsol','backcheck_coils','coils_paper_table1_case1_gen4.csv');
model = build_coil_backcheck(csv,"case1","paper_table1");
```

交接到队友的真值后，可运行实际回代。`ModelPath` 可用于区分不同工况的轻量模型；默认模型路径为 `comsol/backcheck_coils/ees_coil_backcheck_clean.mph`。

```matlab
csv = fullfile('results','models','coils_improved_vpees_case1.csv');
model = build_coil_backcheck(csv,"case1","improved_vpees");
backcheck = compare_coil_backcheck("case1","improved_vpees",CoilCsv=csv);
```

`build_coil_backcheck` 将 `mf.Bx`、`mf.By`、`mf.Bz` 以 T 写到 `results/backcheck/fields/coil_<method>_<case>_z<depth>.csv`。脚本以 `excludedata='on'` 保存轻量 MPH，当前会话中的模型可以继续查看解和绘图。提交前用 COMSOL 重新打开 MPH，检查网格与解状态及 5 MB 大小限制。 [COMSOL mphsave 说明](https://doc.comsol.com/6.3/doc/com.comsol.help.llmatlab/llmatlab_ug_ref.9.58.html)

## 在 COMSOL 图形界面操作

1. 在 3D 模型向导中选 `AC/DC > 电磁场 > 磁场 (mf)` 及`稳态`。几何单位设为 m，在原点建立半径 120 m 的球作为起始外域。外域设为自由空间（相对磁导率为 1），外球采用磁绝缘，背景场为零。
2. 按 CSV 每行添加参数曲线，使用 `s∈[0,2π]`。在圆心平移前，X 环为 `(0,R cos(s),R sin(s))`，Y 环为 `(R sin(s),0,R cos(s))`，Z 环为 `(R cos(s),R sin(s),0)`。形成联合体并保留环对应的内部边。若拓扑将环拆成多段，逐段检查边方向。
3. 在 `mf` 下对每环添加`边电流`。顺着 COMSOL 红箭头为正。箭头与参数递增方向一致时输入 CSV 电流，方向相反时输入相反数。可逐环通入物理方向 +1 A，在距圆心轴向 $2R$ 的点核对磁感应强度轴向分量为正。 [COMSOL Edge Current](https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_magnetic_fields.08.080.html)
4. 对圆环边局部细化，自由四面体划分球域，运行稳态。将外球依次扩展，例如 120 → 160 m，并加密环与采样区网格。在固定采样点复算相邻设置的矢量相对差，同时和积分场比较。论文中记录半径、网格设置、自由度与误差变化。
5. 在结果中创建五个切平面。按 `x,y=-40:2:40 m` 在各平面导出数据，保存统一六列 `x_m,y_m,z_m,Bx_T,By_T,Bz_T`，移除 COMSOL 注释行并保留 1681 个坐标。确认 `+15 m` 文件名有加号。随后运行 `compare_coil_backcheck`，得到误差表、共享模值色标切面，以及 `y=0,z=-15 m` 的三分量龙骨线。
6. 三维磁力线分别从两个已求解的三维模型生成。使用同一组空间种子、同一视角和色标，避开线电流几何。线圈使用 `(mf.Bx,mf.By,mf.Bz)`，艇体使用 `mu0_const*(mfnc.redHx,mfnc.redHy,mfnc.redHz)` 三个分量。保存求解结果供分析后，再用无解和无网格的副本交接。

## 误差表

`compare_coil_backcheck` 首先对齐同坐标处的三分量，然后输出矢量 RE、平均误差、RMSE、最大误差、龙骨线 RMSE，以及 X/Y/Z 分量各自的 RMSE。提供线圈 CSV 时同时输出 `FEM–积分场` 和 `积分场–艇体参考场` 两类误差，用来判断主要偏差来自数值建模还是等效源逼近。带 `data_source=demo` 的 [样例验收结果](../../results/demo/exp4/backcheck/) 使用已知 2% 缩放的合成参考，演示坐标配准与误差计算。
