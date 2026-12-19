# COMSOL 6.3 通电圆环回代

回代使用 AC/DC 模块中的三维磁场 `mf` 和稳态研究。通电圆环以闭合线电流表示。候选场和艇体扰动场均输出笛卡尔三分量，单位为 T。

## 线圈输入

```text
loop_id,axis_type,center_x_m,center_y_m,center_z_m,radius_m,current_A
```

`axis_type` 为 `X`、`Y` 或 `Z`。正电流的右手法向沿对应正轴。附带的 [五环 CSV](coils_paper_table1_case1_gen4.csv) 来自陈功轩等的表 1 第 4 代，半径与圆心约定见该文第 4.1 节。团队反演使用 `results/models/coils_baseline_ees_<case>.csv` 或 `coils_improved_vpees_<case>.csv`。每次更换输入表后重新生成几何和核对方向。 [陈功轩等，物理学报 75(7)，070803 (2026)](https://doi.org/10.7498/aps.75.20251595)

## 使用 LiveLink for MATLAB

启动 COMSOL 6.4 LiveLink for MATLAB。从仓库根目录运行批处理入口；它会先逐环用 +1 A 核对边电流右手方向，再分别求解两组 case1 反演线圈，比较 80 m 近场域的 12/8 m 局部网格，并导出最细档结果。

```matlab
comsolRoot = 'F:\Downloads\comsol\COMSOL64\Multiphysics';
addpath(fullfile(comsolRoot,'mli'));
[port,~] = mphstartcomsolmphserver('comsolpath',comsolRoot, ...
    'np',4,'silent','on','timeout',120,'hide','on');
mphstart(port);
addpath(fullfile(pwd,'comsol','backcheck_coils'));
outputs = run_teamleader_backcheck;
```

如需单独重算一种线圈，可明确指定输入参数 CSV。几何与背景场只含真空和线圈电流，不叠加地磁背景：

```matlab
csv = fullfile('results','models','coils_improved_vpees_case1.csv');
model = build_coil_backcheck(csv,"case1","improved_vpees", ...
    CoreRadius_m=80,CoreMaxSize_m=5,FarMaxSize_m=100,Radius_m=300);
backcheck = compare_coil_backcheck("case1","improved_vpees",CoilCsv=csv);
```

`build_coil_backcheck` 使用 300 m 外球，并把 `|x|,|y|,|z|<=80 m` 的近场域与远场分区；近场与圆环边分别设置局部尺寸，远场最大尺寸默认 100 m。`mf.Bx`、`mf.By`、`mf.Bz` 以 T 写到 `results/backcheck/fields/coil_<method>_<case>_z<depth>.csv`。批处理结果包括：

- `coil_backcheck_mesh_convergence.csv`：五个评估平面上相邻局部网格的矢量相对变化、RMSE 和最大点差；
- `coil_backcheck_edge_signs_case1.csv`：逐环自动校核的电流方向；
- `coil_backcheck_metrics_baseline_ees_case1.csv`、`coil_backcheck_metrics_improved_vpees_case1.csv` 及合并表：COMSOL 场—艇体扰动场、COMSOL 场—毕奥–萨伐尔积分、积分场—艇体扰动场三组误差；
- `coil_backcheck_<method>_case1.pdf/png`：`z=-15 m` 场图、矢量残差图及 `y=0` 龙骨线分量对比；
- `ees_coil_backcheck_clean.mph`：关闭网格/求解数据后的轻量模型。

批处理用 `verify_clean_coil_model` 重新打开 MPH，断言文件小于 5 MB 且不含网格和求解。若最细相邻网格相对变化仍超过 3%，应在 `CoreSizes_m` 中继续细化，不能把未收敛结果标记为通过。 [COMSOL mphsave 说明](https://doc.comsol.com/6.3/doc/com.comsol.help.llmatlab/llmatlab_ug_ref.9.58.html)

## 在 COMSOL 图形界面操作

1. 在 3D 模型向导中选 `AC/DC > 电磁场 > 磁场 (mf)` 及`稳态`。几何单位设为 m，在原点建立半径至少 300 m 的球形空气域，并在 80 m 半径处分割近场/远场网格区。外域设为自由空间（相对磁导率为 1），采用磁绝缘边界，背景场为零。
2. 按 CSV 每行添加参数曲线，使用 `s∈[0,2π]`。在圆心平移前，X 环为 `(0,R cos(s),R sin(s))`，Y 环为 `(R sin(s),0,R cos(s))`，Z 环为 `(R cos(s),R sin(s),0)`。形成联合体并保留环对应的内部边。若拓扑将环拆成多段，逐段检查边方向。
3. 在 `mf` 下对每环添加`边电流`，电流参数为 `Ie`。顺着 COMSOL 红箭头为正；若方向相反，调整该环电流符号。逐环通入物理方向 +1 A，在轴向点核对磁感应强度分量符号；自动建模脚本会逐环与毕奥–萨伐尔解进行方向检查。 [COMSOL Edge Current](https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_magnetic_fields.08.080.html)
4. 对圆环边、80 m 内近场域分别设置局部细网格，外侧远场用粗网格，使用自由四面体网格求解。固定外球半径 300 m 和远场尺寸，逐档细化近场尺寸，在五个采样平面比较相邻网格的三分量相对差；另将有限元场与毕奥–萨伐尔积分场逐点比较。
5. 在结果中创建五个切平面。按 `x,y=-40:2:40 m` 在各平面导出数据，保存统一六列 `x_m,y_m,z_m,Bx_T,By_T,Bz_T`，移除 COMSOL 注释行并保留 1681 个坐标。确认 `+15 m` 文件名有加号。随后运行 `compare_coil_backcheck`，得到误差表、共享模值色标切面，以及 `y=0,z=-15 m` 的三分量龙骨线。
6. 三维磁力线分别从两个已求解的三维模型生成。使用同一组空间种子、同一视角和色标，避开线电流几何。线圈使用 `(mf.Bx,mf.By,mf.Bz)`，艇体使用 `mu0_const*(mfnc.redHx,mfnc.redHy,mfnc.redHz)` 三个分量。保存求解结果供分析后，再用无解和无网格的副本交接。

## 误差表

`compare_coil_backcheck` 首先对齐同坐标处的三分量，然后输出矢量 RE、平均误差、RMSE、最大误差、龙骨线 RMSE，以及 X/Y/Z 分量各自的 RMSE。提供线圈 CSV 时同时输出 `FEM–积分场` 和 `积分场–艇体参考场` 两类误差，用来判断主要偏差来自数值建模还是等效源逼近。带 `data_source=demo` 的 [样例验收结果](../../results/demo/exp4/backcheck/) 使用已知 2% 缩放的合成参考，演示坐标配准与误差计算。
