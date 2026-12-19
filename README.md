# 基于分级群智能优化的舰艇电性等效源磁场建模及与磁偶极子阵列、有限元仿真的多维对比研究

**Ship Magnetic Field Modeling via Hierarchical Swarm-Optimized Electrical Equivalent Sources: Variable-Projection Acceleration and Multi-Dimensional Comparison with Magnetic Dipole Arrays and Finite-Element Simulations**

[![MATLAB](https://img.shields.io/badge/MATLAB-R2022b%2B-0076A8.svg)](#4-快速复现与使用指南)
[![COMSOL](https://img.shields.io/badge/COMSOL_Multiphysics-6.3%2F6.4_AC%2FDC-1F5A9E.svg)](#42-三维有限元正演与物理线圈回代可选)
[![LaTeX](https://img.shields.io/badge/Paper-XeLaTeX-008080.svg)](#43-论文源码编译)
[![Units](https://img.shields.io/badge/Physical_Units-Strict_SI-2E8B57.svg)](#3-物理坐标系与统一模型接口)

---

## 1. 研究背景与核心工作

舰艇空间感应扰动磁场的高精度反演建模与物理复现是水下磁隐身消磁、航空磁异常探测（MAD）及海上磁诱饵设计的核心理论基础。传统点磁偶极子及“旋转椭球 + 磁偶极子阵列”混合磁性等效源存在**加密排布时核矩阵奇异值指数坍塌引发严重病态过拟合**以及**抽象虚拟磁矩难以直接转化为物理通电绕组**两项固有局限；而现有电性等效源（EES）基准方法在“固定圆环半径 + 中轴线整数网格 + 内层随机群智能迭代搜电流”架构下，仍面临双层嵌套寻优耗时高、首尾定半径圆环刺出流线船壳及指挥台围壳垂向非对称畸变表征受限等问题。

本仓库构建了**“三维薄壳有限元正演基准 — 电/磁等效源理论与算法创新 — 多维工程极限工况横向评测 — 三维传导电流有限元物理线圈回代”**的完整闭环研究与开源复现代码库，主要内容包括：

1. **三轴载流圆环完全椭圆积分闭式算子底座**：从毕奥-萨伐尔定律与局部柱坐标变换出发，建立基于第一、二类完全椭圆积分 $K(m), E(m)$ 的毫秒级向量化正向核函数（与自适应高精度数值求积相对偏差 $< 1.5\times 10^{-14}$，空间中心差分归一化散度 $\le 1.73\times 10^{-10}$）。
2. **改进型变投影电性等效源方法（VP-EES）**：利用空间磁场对各环电流的严格线性可分离特性，引入自适应岭阻尼奇异值变投影（Variable Projection）一步解析消去内层电流变量，将反演速度较内层随机烟花算法提升 **$35.9 \sim 219.0$ 倍**；同时构建贴合潜艇首尾锥度的变半径包络 $R_{\mathrm{hull}}(u)$、指挥台围壳垂向偏置窗口 $w_j$ 与核矩阵条件数对数铰链软约束，并通过 `M0 -> M1 -> M2 -> M3` 四级递进控制变量消融实验量化各模块的独立增益。
3. **600 m 大域铁磁潜艇三维薄壳约化场有限元正演基准**：基于 COMSOL `mfnc` 约化磁标势与二维切向磁屏蔽薄壳边界（`748,001` 自由度，三层嵌套网格收敛误差 `1.42%`，同心铁磁球壳解析校核误差 `≤ 3.07%`），消除常规小截断域逾 `100 nT` 的盒壁镜像反射伪影，提供三种典型地磁背景工况、五层空间采样高度面的标准扰动场数据集。
4. **五模型多维极限评测与百万自由度三维物理线圈回代**：在统一测试基准下系统对比 **Baseline EES (EFWA)**、**Improved VP-EES** 与三种磁性混合源求解器（**Magnetic OLS / L-curve Tikhonov / MOPSO**）在 `±10 nT` 强噪干扰、四平面跨深度/高空双向外推及消磁站 3 航迹稀疏观测（仅 `7.32%` 测点）下的性能边界，并将反演所得 5 环物理参数直接回代至 `153.6` 万自由度三维传导电流有限元模型（COMSOL `mf`）完成物理闭环验证。

---

## 2. 核心实验指标概览

| 评估维度 | 基准电性源 Baseline EES (EFWA) | 传统磁性混合源 (OLS / Tikhonov / MOPSO) | 本文改进型电性源 **VP-EES** |
| :--- | :---: | :---: | :---: |
| **单次反演求解耗时** | `156.2 ~ 167.5 s` (`1.0×`) | `0.02 ~ 1.8 s`（线性核 / 多目标粒子群） | **`2.42 ~ 4.67 s`（提速 `35.9× ~ 64.6×`；纯 VP 达 `219.0×`）** |
| **核矩阵条件数 $\kappa_2$** | `8.84 ~ 27.90` | 加密时飙升至 $8.46\times 10^{11}$（`Nd=5` 时 `4781.5`，MOPSO `28.2 ~ 36.0`） | **`22.11 ~ 44.35`（全程良态受控）** |
| **主建模面（`z = -15 m`）无噪误差** | `1.41% ~ 2.33%` | `0.62% ~ 1.26%` | **`0.63% ~ 0.88%`（定阶模式 `0.63% ~ 0.77%`）** |
| **`±10 nT` 强噪干扰误差（均值 ± 标准差）** | `1.75% ~ 2.78%`（`±0.26% ~ 0.55%`） | `Nd ≥ 20` 时 OLS 外推崩溃至 `469.6%`；正则化后 `0.62% ~ 1.28%` | **`0.64% ~ 0.80%`（标准差仅 `±0.01% ~ 0.06%`）** |
| **近场浅层（`z = -10 m`）向内外推误差** | `6.44% ~ 10.71%`（首尾圆环刺出艇壳） | `1.03% ~ 2.31%` | **`1.77% ~ 2.98%`（较基准电性源降低 `60% ~ 75%`）** |
| **消磁站 3 航迹稀疏留出泛化（`123 / 1681` 点）** | `1.31% ~ 3.04%` | `0.62% ~ 1.28%` | **`0.62% ~ 0.82%`（较基准电性源降低 `38% ~ 80%`）** |
| **三维 `mf` 物理通电线圈有限元回代误差** | `2.16%`（`-15 m`）/ `4.41%`（`-10 m`，8 环） | 仅输出抽象点偶极矩，需二次逆向磁-电换算 | **`2.01%`（`-15 m`）/ `3.04%`（`-10 m`，仅 5 环）** |

---

## 3. 仓库目录结构与物理接口规范

### 3.1 目录架构

```text
ship-mag-ees-modeling/
├── README.md                          # 项目总览、物理规范与全流程复现指南
├── main_run_all.m                     # 纯 MATLAB 全实验流水线一键复现总入口
├── data/                              # 铁磁潜艇三维薄壳有限元标准扰动场数据集 (3 工况 × 5 高度面)
│   ├── README.md                      # 数据工况参数、网格收敛指标与六列 CSV 格式说明
│   ├── sub_case{1..3}_z{-15,-10,-20,-30,+15}.csv
│   └── sub_surface_case1.csv          # 船壳与围壳表面切向磁感应强度分布采样
├── src/
│   ├── common/                        # 三轴载流圆环完全椭圆积分闭式算子、误差评估与单元测试
│   ├── exp1_baseline_ees/             # 增强型烟花算法 (EFWA) 基准电性等效源迭代建模复现
│   ├── exp2_improved_ees/             # 改进型变投影电性等效源 (VP-EES) 求解器与四级消融实验
│   ├── exp3_magnetic_dipole/          # 磁偶极子阵列 + 旋转椭球混合模型、SVD 病态谱与 OLS/Tikhonov/MOPSO
│   └── exp4_cross_eval/               # 五模型三大工程工况（抗噪/四平面外推/三航迹稀疏）统一横向评测
├── comsol/
│   ├── forward_submarine/             # 潜艇三维薄壳约化场 (mfnc) 正演脚本、球壳解析校核与轻量 .mph 模型
│   └── backcheck_coils/               # 反演等效通电圆环阵列的三维传导电流场 (mf) 物理回代脚本与轻量 .mph 模型
├── results/
│   ├── models/                        # 预训练模型 (.mat) 与可直接绕制的物理线圈参数表 (coils_*.csv)
│   ├── tables/                        # 四级消融定量对比表、磁性源奇异值诊断表与横向评测汇总表 (.csv/.tex)
│   ├── figures/                       # 各实验模块输出的双格式高清学术图表 (.pdf/.png)
│   └── backcheck/                     # 三维有限元通电线圈回代场切片、网格收敛记录与三方交叉误差图表
└── paper/                             # 中文学术论文完整 LaTeX 源码 (main.tex, ch1~ch6) 与编译成品 (main.pdf)
```

### 3.2 全局坐标系与统一模型接口

- **国际单位制（SI）与右手坐标系**：全仓库底层计算与数据文件严格统一为长度 `m`、电流 `A`、磁感应强度 `T`、磁矩 `A·m²`、$\mu_0 = 4\pi \times 10^{-7}\ \text{H/m}$。潜艇纵向主轴沿 $+x$（艇长 `32 m`，$x \in [-16, 16]\ \text{m}$，主耐压壳最大半径 `2.5 m`，壳厚 `0.05 m`，$\mu_{\mathrm{r}} = 700$），$+y$ 指向右舷，$+z$ 垂直向上（水下平面满足 $z < 0$，背侧指挥台围壳顶高 $z = +4.2\ \text{m}$）。所有 `.csv` 数据均存储**扣除均匀背景地磁场后的纯感应扰动场**。
- **统一训练与预测接口**：三大等效源模块遵循完全一致的函数签名，便于独立调用或扩展新方法：
  ```matlab
  model  = train_<tag>(pts_xyz, B_meas, opts);   % <tag>: baseline_ees | improved_vpees | magnetic_hybrid
  B_pred = predict_<tag>(model, query_xyz);      % 输入坐标 K×3 (m)，输出预测扰动场 K×3 (T)
  ```

---

## 4. 快速复现与使用指南

### 4.1 纯 MATLAB 全流程一键复现（无需安装 COMSOL）

仓库 `data/` 与 `results/backcheck/fields/` 已完整包含经网格无关性验证的三维有限元正演数据与回代场切片。在 **MATLAB R2022b 及以上版本**（仅依赖内置基础数学库，无需额外商业工具箱）中打开仓库根目录并运行：

```matlab
% 一键依次执行：椭圆积分算子物理校核 -> 实验 1 (EFWA 基准) -> 实验 2 (VP-EES 四级消融)
% -> 实验 3 (磁性混合源病态剖析与三求解器) -> 实验 4 (三大工程工况横向评测) -> 物理线圈回代核验
report = main_run_all();
```

也可按需单独运行任意子模块的单元测试或实验脚本：

```matlab
% 仅运行算子与各模块回归自检（约 10 秒）
addpath('src/common', 'src/exp1_baseline_ees', 'src/exp2_improved_ees', ...
        'src/exp3_magnetic_dipole', 'src/exp4_cross_eval');
test_common_operators();
test_stage1_operators();
test_magnetic_hybrid();
test_exp4_workflow();

% 按需单独复现某一模块实验
report_exp2 = main_run_all(struct('run_exp1', false, 'run_exp2', true, ...
                                  'run_exp3', false, 'run_exp4', false));
```

### 4.2 三维有限元正演与物理线圈回代（可选，需 COMSOL LiveLink）

若本地安装了 **COMSOL Multiphysics 6.3 / 6.4（含 AC/DC 模块与 LiveLink for MATLAB）**，可直接打开轻量级模型 [`comsol/forward_submarine/submarine_forward_review_light.mph`](comsol/forward_submarine/submarine_forward_review_light.mph) 与 [`comsol/backcheck_coils/ees_coil_backcheck_clean.mph`](comsol/backcheck_coils/ees_coil_backcheck_clean.mph) 检视三维几何与物理场设置，或通过 LiveLink 脚本从头重算全部三维有限元结果：

- 潜艇薄壳正演、网格无关性与同心球壳解析校核：详见 [`data/README.md`](data/README.md) 与 [`comsol/forward_submarine/geometry_note.md`](comsol/forward_submarine/geometry_note.md)；
- 反演等效圆环阵列的三维 `mf` 传导电流物理回代：详见 [`comsol/backcheck_coils/README.md`](comsol/backcheck_coils/README.md)。

### 4.3 论文源码编译

论文完整 LaTeX 源码位于 [`paper/`](paper/) 目录，采用 `ctexart` 双栏学术期刊排版（需 **TeX Live 2023+** 的 `xelatex` 引擎）：

```bash
cd paper
xelatex main.tex
xelatex main.tex
```

编译生成的正式论文为 [`paper/main.pdf`](paper/main.pdf)。

---

## 5. 作者与贡献声明

本研究为华中科技大学《电磁场与电磁波》课程论文（2026 年 12 月），由五位共同第一作者（Equal Contribution）协作完成：

- **潘浩睿\***：总体架构统筹、改进型变投影电性等效源（VP-EES）与三维流线包络/围壳垂向偏置理论建模及四级递进消融实验；
- **刘彦廷\***：铁磁潜艇三维薄壳约化场有限元正演建模、三层嵌套网格无关性验证、同心球壳解析校核与标准扰动场数据集构建；
- **李含曦\***：三轴载流圆环完全椭圆积分闭式正向算子构建与多重物理定律校核、增强型烟花算法（EFWA）基准电性源迭代建模复现；
- **张博思进\***：磁偶极子阵列与均匀磁化旋转椭球混合等效源建模、奇异值病态过拟合机理剖析及 OLS / Tikhonov L 曲线 / MOPSO 求解对比；
- **常宇博\***：多维工程极限工况（强噪干扰、跨深度/高空双向外推、消磁站三航迹稀疏采样）横向评测体系及等效通电圆环阵列的三维有限元物理场回代验证；
- 五位作者共同完成论文撰写与审校。

---

## 6. 主要参考文献

1. 陈功轩, 王磊, 程军胜, 刘士苋, 王心怡, 王秋良. 一种面向应用的电性等效源舰船磁场建模方法 [J]. *物理学报*, 2026, 75(7): 070803.
2. Golub G H, Pereyra V. The differentiation of pseudo-inverses and nonlinear least squares problems whose variables separate [J]. *SIAM Journal on Numerical Analysis*, 1973, 10(2): 413–432.
3. 戴忠华, 周穗华, 张晓兵. 多目标优化的舰船磁场建模方法 [J]. *国防科技大学学报*, 2020, 42(5): 138–145.
4. 刘芙妍, 颜冰, 林春生. 磁偶极子阵列模型的适用性研究与优化分析 [J]. *兵工学报*, 2019, 40(9): 1872–1879.
5. 王锴松, 刘胜道, 周国华, 宗敬文. 地磁模拟法测量舰船感应磁场的数值模拟 [J]. *兵工学报*, 2018, 39(4): 748–755.
6. Hansen P C, O'Leary D P. The use of the L-curve in the regularization of discrete ill-posed problems [J]. *SIAM Journal on Scientific Computing*, 1993, 14(6): 1487–1503.
