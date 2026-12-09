# 《电磁场与电磁波》课程论文（选题 A8）五人分工与 Agent 辅助开发指南

> **协作仓库**：`https://github.com/phrpan/ship-mag-ees-modeling.git`  
> **课题定位**：**选题 A8（融合 A7 定量横向对比）**——《基于分级群智能优化的舰艇电性等效源磁场建模及与磁偶极子阵列、有限元仿真的多维对比研究》  
> **协作原则**：**“一人包干一块完整拼图，接口标准化交接，最后五人共同统稿”**。每人负责一个边界清晰、物理与逻辑完全自洽的独立模块，绝不零碎拆活；任何成员拿到本文档后，均可直接复制专属指令在 AI Agent（Antigravity / Cursor / Claude Code 等）辅助下零等待开工。

---

## 一、项目全局蓝图与五块拼图咬合关系

课程最终要求提交 **“程序代码与仿真模型 + 程序运行说明 + 课程论文（含理论模型、MATLAB 数值计算、仿真软件对比验证七大章节）”** 三部分。

围绕 2026 年《物理学报》最新前沿论文（陈功轩等，《一种面向应用的电性等效源舰船磁场建模方法》）与 COMSOL 6.3 官方潜艇基准模型，我们将总任务切分为 **5 块独立且环环相扣的核心模块**：

```mermaid
flowchart TD
    M1["【组员 1】潜艇有限元正演基准模块<br/>(comsol/forward_submarine/ & data/)<br/>铁磁薄壳约化场仿真 + 网格验证 + 多平面真值CSV导出"] -->|"交接标准 CSV 真值<br/>与艇体精确几何尺寸"| M2
    M1 -->|"交接标准 CSV 真值<br/>与艇体精确几何尺寸"| ML
    M1 -->|"交接标准 CSV 真值"| M3

    M2["【组员 2】基准电性源理论与复现模块<br/>(src/common/ & src/exp1_baseline_ees/)<br/>三轴圆环椭圆积分底座 + 陈功轩(2026)分级烟花算法复现"] -->|"交接公共圆环正向算子<br/>biot_savart_loop.m"| ML
    M2 -->|"交接基准电性源接口与模型"| M4

    ML["【组长】总架构统筹 & 改进型电性源创新模块<br/>(src/exp2_improved_ees/)<br/>变投影解析加速 + 艇体变半径包络与围壳偏置 + 消融实验"] -->|"交接改进型电性源接口、<br/>模型与线圈物理参数表"| M4

    M3["【组员 3】传统磁性混合等效源与病态抑制模块<br/>(src/exp3_magnetic_dipole/)<br/>偶极子/旋转椭球混合核矩阵 + SVD病态谱 + 正则化/MOPSO"] -->|"交接磁性混合源接口与模型"| M4

    M4["【组员 4】多维工程工况横向评测与物理线圈回代模块<br/>(src/exp4_cross_eval/ & comsol/backcheck_coils/)<br/>抗噪/跨深度外推/稀疏航迹大比武 + COMSOL mf 通电圆环物理回代"] --> FINAL["【五人共同统稿】<br/>每人定稿各自负责的核心论文章节<br/>组长牵头总装合拢全文与一键复现包"]
```

---

## 二、全组最高铁律：物理坐标系、交接契约与公式勘误

> ⚠️ **Agent 开发强制规范**：所有成员在让 AI Agent 写第一行代码前，**必须要求 Agent 严格遵守本章的数据格式与函数签名契约**。只要输入输出严丝合缝，五个模块的交接就能一次拼装成功！

### 2.1 全局物理坐标系与潜艇基准参数
* **统一国际单位制（SI）**：所有代码内部运算与落盘数据强制采用国际单位制——长度 `m`，电流 `A`，磁感应强度 `T`，磁矩 `A·m²`，真空磁导率 $\mu_0 = 4\pi \times 10^{-7}\ \text{H/m}$。（仅在绘图坐标轴显示或叠加 `nT` 噪声时按 $1\ \text{nT} = 10^{-9}\ \text{T}$ 换算）。
* **潜艇几何与轴向定义**（对齐 COMSOL `magnetic_signature_submarine` 模型）：
  * **$+X$ 轴**：沿潜艇主轴纵向（总长约 $32\text{ m}$，艇体中心对齐坐标原点 $(0,0,0)$，主体分布于 $x \in [-16, 16]\text{ m}$）；
  * **$+Y$ 轴**：指向舷侧横向（左右对称面为 $y=0$）；
  * **$+Z$ 轴**：垂直向上（主耐压壳中心轴位于 $y=0, z=0$，主壳体半径 $R_0 = 2.5\text{ m}$；指挥台围壳向 $+Z$ 突出；**水下测量平面均为 $z < 0$**）；
  * **铁磁壳体属性**：相对磁导率 $\mu_r = 700$，等效薄壳厚度 $d_s = 0.05\text{ m}$，外部水域相对磁导率 $\mu_r = 1$。
* **三组标准背景地磁场工况 $\vec{B}_{\text{ext}}$**：
  1. `case1`（1号潜艇 - 极地垂直场，对标原论文 4.2 节）：$\vec{B}_{\text{ext},1} = [0,\ 0,\ -5.0\times 10^{-5}]\ \text{T}$
  2. `case2`（2号潜艇 - 低纬斜交场，对标原论文 4.3 节）：$\vec{B}_{\text{ext},2} = [2.8\times 10^{-5},\ 0,\ -2.3\times 10^{-5}]\ \text{T}$
  3. `case3`（3号拓展 - 三轴全分量斜航向场，检验三维通用性）：$\vec{B}_{\text{ext},3} = [2.5\times 10^{-5},\ 1.5\times 10^{-5},\ -3.5\times 10^{-5}]\ \text{T}$
* **标准平面采样网格**：
  * 水平范围：$x \in [-40, 40]\text{ m}$，$y \in [-40, 40]\text{ m}$，步长 $\Delta x = \Delta y = 2\text{ m}$（共 $41 \times 41 = 1681$ 个网格点）。
  * 5 个标准高度平面：
    * **$z = -15\text{ m}$**：**主建模反演平面**（三大建模模块仅使用此平面的数据训练反演参数！）
    * **$z = -10\text{ m}$**：**向内（近场浅层）外推测试面**
    * **$z = -20\text{ m}$**、**$z = -30\text{ m}$**：**向外（远场深层）外推测试面**
    * **$z = +15\text{ m}$**：**艇体上方（反潜航空磁探）非对称外推测试面**

### 2.2 数据交接契约 1：潜艇磁场真值 `.csv`（组员 1 $\rightarrow$ 全组）
存放路径：`data/sub_<case>_z<depth>.csv`（如 `data/sub_case1_z-15.csv`、`data/sub_case2_z+15.csv`）。
* **表头固定为 6 列纯英文（首行为列名，其后 1681 行数值，无多余说明文字）**：
  ```csv
  x_m,y_m,z_m,Bx_T,By_T,Bz_T
  ```
* **物理量铁律**：`Bx_T, By_T, Bz_T` **必须存储扣除背景地磁场后的潜艇约化/扰动磁感应强度**（即 $\vec{B}_{\text{anom}} = \vec{B}_{\text{total}} - \vec{B}_{\text{ext}} = \mu_0 \vec{H}_{\text{red}}$），严禁导出含背景地磁场的总场！

### 2.3 模型交接契约 2：反演算法标准接口与模型包（组员 2 / 组长 / 组员 3 $\rightarrow$ 组员 4）
为了让组员 4 能将三套模型无缝接入抗噪、跨深度外推和稀疏测线横向评测台，三大建模模块必须统一遵守以下 **MATLAB 函数签名与模型文件规范**：

1. **统一训练与预测函数接口**：
   * **训练函数**：`model = train_<module_tag>(pts_xyz, B_meas, opts)`
     * 输入：`pts_xyz` 为 $M\times 3$ 测点坐标矩阵 `[x, y, z]`（单位 `m`）；`B_meas` 为 $M\times 3$ 测量磁感应强度矩阵 `[Bx, By, Bz]`（单位 `T`）；`opts` 为可选超参数结构体（传空 `struct()` 时使用各模块最优默认配置）。
     * `<module_tag>` 固定命名：组员 2 为 `baseline_ees`，组长为 `improved_vpees`，组员 3 为 `magnetic_hybrid`（通过 `opts.solver = 'ols' | 'tikhonov' | 'mopso'` 切换求解器）。
   * **预测外推函数**：`B_pred = predict_<module_tag>(model, query_xyz)`
     * 输入：训练好的 `model` 结构体与任意目标平面测点 `query_xyz`（$K\times 3$，单位 `m`）；
     * 输出：模型在该目标点集预测的三分量磁感应强度 `B_pred`（$K\times 3$，`[Bx, By, Bz]`，单位 `T`）。

2. **标准预训练模型文件（存入 `results/models/`）**：
   * 命名：`model_<method>_<case>.mat`（保存变量 `model`，内含字段 `method_name`, `case_id`, `runtime_sec`, `cond_num`, `singular_values`, `train_RE`, `iter_history`, `params`）。
   * **电性源额外导出物理线圈参数表**（组员 2 与组长各自导出至 `results/models/coils_<method>_<case>.csv`，直接交接给组员 4 导入 COMSOL `mf` 建立真实通电圆环回代仿真）：
     ```csv
     loop_id,axis_type,center_x_m,center_y_m,center_z_m,radius_m,current_A
     ```
     *(其中 `axis_type` 取 `'X'`, `'Y'`, `'Z'`，分别代表圆环法向轴线沿 $+X, +Y, +Z$ 右手螺旋方向)*。

### 2.4 统一评价指标与【原论文重大印刷笔误预警】

1. **统一三维三分量误差指标**（对齐陈功轩论文式 15–17，$M$ 为评估点数量）：
   * **适应度函数**（$\alpha = 10^{16}$）：
     $$F = 10^{16} \times \sum_{i=1}^{M}\left\|\vec{B}_{\text{calc}}^{(i)} - \vec{B}_{\text{meas}}^{(i)}\right\|_2^2$$
   * **相对残差 $\text{RRE}$**（对观测数据匹配度）与 **真实相对误差 $\text{RE}$**（对无噪真值恢复度）：
     $$\text{RRE} = \frac{\sqrt{\sum_{i=1}^{M}\left[(B_{x,\text{calc}}^{(i)}-B_{x,\text{meas}}^{(i)})^2 + (B_{y,\text{calc}}^{(i)}-B_{y,\text{meas}}^{(i)})^2 + (B_{z,\text{calc}}^{(i)}-B_{z,\text{meas}}^{(i)})^2\right]}}{\sqrt{\sum_{i=1}^{M}\left[(B_{x,\text{meas}}^{(i)})^2 + (B_{y,\text{meas}}^{(i)})^2 + (B_{z,\text{meas}}^{(i)})^2\right]}}$$
     $$\text{RE} = \frac{\sqrt{\sum_{i=1}^{M}\left[(B_{x,\text{calc}}^{(i)}-B_{x,\text{true}}^{(i)})^2 + (B_{y,\text{calc}}^{(i)}-B_{y,\text{true}}^{(i)})^2 + (B_{z,\text{calc}}^{(i)}-B_{z,\text{true}}^{(i)})^2\right]}}{\sqrt{\sum_{i=1}^{M}\left[(B_{x,\text{true}}^{(i)})^2 + (B_{y,\text{true}}^{(i)})^2 + (B_{z,\text{true}}^{(i)})^2\right]}}$$

2. **🚨 原论文致命印刷笔误预警（涉及电性源全员必看！）**：  
   经毕奥-萨伐尔叉乘与磁通连续性定理（$\nabla \cdot \vec{B} = 0$）严格核验，**陈功轩（2026）论文第 3 页式 (4)（轴线朝 $Z$ 方向的电流环）中，$B_z$ 积分式最前面多印了一个负号 `−`**！
   * 若照抄该负号，会导致 $B_z$ 与 $B_x, B_y$ 极性相反、散度不为零，回代 COMSOL 通电线圈时磁场方向彻底错误！
   * **严格遵循右手螺旋定则（四指沿正电流 $I>0$ 方向，大拇指指向 $+X, +Y, +Z$ 正方向）的正确三轴圆环公式**（设场点相对圆心位移 $\Delta x = x_i - u_j,\ \Delta y = y_i - v_j,\ \Delta z = z_i - w_j$）：
     * **轴线朝 $+X$**（圆环在局部 $yz$ 面，$\vec{l}'=(0, R\cos\theta, R\sin\theta)$）：
       $$B_x = \frac{\mu_0 I R}{4\pi}\int_0^{2\pi}\frac{R - \Delta z\sin\theta - \Delta y\cos\theta}{\rho_x^3}\,d\theta,\quad B_y = \frac{\mu_0 I R}{4\pi}\int_0^{2\pi}\frac{\Delta x\cos\theta}{\rho_x^3}\,d\theta,\quad B_z = \frac{\mu_0 I R}{4\pi}\int_0^{2\pi}\frac{\Delta x\sin\theta}{\rho_x^3}\,d\theta$$
     * **轴线朝 $+Y$**（圆环在局部 $zx$ 面，$\vec{l}'=(R\sin\theta, 0, R\cos\theta)$）：
       $$B_x = \frac{\mu_0 I R}{4\pi}\int_0^{2\pi}\frac{\Delta y\sin\theta}{\rho_y^3}\,d\theta,\quad B_y = \frac{\mu_0 I R}{4\pi}\int_0^{2\pi}\frac{R - \Delta x\sin\theta - \Delta z\cos\theta}{\rho_y^3}\,d\theta,\quad B_z = \frac{\mu_0 I R}{4\pi}\int_0^{2\pi}\frac{\Delta y\cos\theta}{\rho_y^3}\,d\theta$$
     * **轴线朝 $+Z$**（圆环在局部 $xy$ 面，$\vec{l}'=(R\cos\theta, R\sin\theta, 0)$，**去除原论文 $B_z$ 前多余负号！**）：
       $$B_x = \frac{\mu_0 I R}{4\pi}\int_0^{2\pi}\frac{\Delta z\cos\theta}{\rho_z^3}\,d\theta,\quad B_y = \frac{\mu_0 I R}{4\pi}\int_0^{2\pi}\frac{\Delta z\sin\theta}{\rho_z^3}\,d\theta,\quad B_z = +\frac{\mu_0 I R}{4\pi}\int_0^{2\pi}\frac{R - \Delta y\sin\theta - \Delta x\cos\theta}{\rho_z^3}\,d\theta$$
   * **向量化加速要求**：在 `src/common/biot_savart_loop.m` 中优先采用局部柱坐标下的第一、二类完全椭圆积分 `[K, E] = ellipke(m)` 闭式向量化实现，并用上述积分公式做单元测试确保误差 $<10^{-13}$。

---

## 三、五人任务详细执行手册（做什么、怎么做、交接产物、Agent 启动指令）

---

### 👑 组长：总架构统筹 & 改进型电性等效源（VP-EES）创新模块
* **归属目录**：`src/exp2_improved_ees/`（以及全局规范把控与最终合稿统筹）

#### 1. 核心任务
负责全组坐标系、接口标准与进度统筹；在技术上独立主刀全篇论文的核心创新部分——针对陈功轩（2026）基准电性源存在的**“内层用随机烟花算法求解纯线性电流耗时慢且有随机误差、外层位置仅做 $1\text{ m}$ 粗网格枚举、圆环半径死锁 $R=2.5\text{ m}$ 且锁死轴线 $y=z=0$”**三大痛点，提出并实现**变投影解析-智能混合分级算法（VP-EES）与贴合艇体三维包络电性源模型**，完成系统性消融实验。

#### 2. 具体怎么做
1. **构建变投影（Variable Projection, VP）双层解耦加速框架**：
   * 调用组员 2 编写的 `src/common/biot_savart_loop.m` 组装核矩阵 $A(\boldsymbol{\theta})$（其中 $\boldsymbol{\theta}$ 为圆环连续坐标与半径参数）。
   * 固定几何参数 $\boldsymbol{\theta}$ 时，内层电流求解直接采用带自适应微量岭阻尼（$\lambda = \lambda_0 \|A^T A\|_F$）的闭式解析解秒求全局最优电流：
     $$\vec{Q}^*(\boldsymbol{\theta}) = \left(A(\boldsymbol{\theta})^T A(\boldsymbol{\theta}) + \lambda I\right)^{-1} A(\boldsymbol{\theta})^T \vec{B}_{\text{meas}}$$
   * 外层采用连续实数域群智能优化算法（连续增强烟花算法 / 自适应粒子群 / 差分进化），以残差平方和加核矩阵条件数软惩罚为目标函数，在连续空间搜索最优几何分布。
2. **引入艇体流线变半径包络 $R(x)$ 与指挥台围壳垂向偏置源**：
   * 依据组员 1 提供的潜艇几何尺寸说明，建立首尾锥度收缩的变半径物理上界约束 $R_{\min} \le R_j \le R_{\text{hull}}(u_j)$；
   * 允许补充调节环在垂向坐标 $w_j \in [-1.0, +2.5]\text{ m}$（指挥台围壳高度区）偏置寻优，赋予电性源刻画潜艇上下半空间垂向非对称磁场的能力。
3. **完成四级递进消融实验（Ablation Study）**：
   * 在 `case1/2/3` 上定量对比：`M0（原论文定半径整数网格+随机搜电流基准）` $\rightarrow$ `M1（定半径整数网格+VP解析电流加速）` $\rightarrow$ `M2（连续轴向位置+流线变半径包络+VP）` $\rightarrow$ `M3（完整版：连续位置+变半径包络+围壳垂向偏置+VP）`，统计求解耗时、矩阵条件数与拟合精度的阶梯式跃升。

#### 3. 交接的产物
- **交接给组员 4**：
  1. 标准训练与预测函数：`src/exp2_improved_ees/train_improved_vpees.m`、`predict_improved_vpees.m`（严格符合第 2.3 节签名）；
  2. 预训练最优模型文件：`results/models/model_improved_vpees_case{1,2,3}.mat`；
  3. 最优等效线圈物理参数表：`results/models/coils_improved_vpees_case{1,2,3}.csv`（供组员 4 导入 COMSOL `mf` 建立通电线圈物理回代模型）。
- **交接至全组统稿**：
  4. 四级消融实验汇总表 `results/tables/ablation_vpees.csv` 与收敛/残差消融对比图（`results/figures/exp2_improved/`）；
  5. 论文独立核心章节 `paper/sec_improved_vpees.md`（或 `.tex`）：《改进型变投影分级加速与三维流线包络电性等效源建模及消融分析》，并牵头最终五人合稿。

#### 4. 🤖 复制给 AI Agent 的启动 Prompt（组长专用）
```text
请先完整阅读本仓库根目录下的 `AGENTS.md` 与 `五人团队分工与Agent辅助开发指南.md`。我是【组长：负责改进型电性等效源（VP-EES）创新模块】，开发目录为 `src/exp2_improved_ees/`。
请检查 `src/common/` 中的公共圆环算子（若组员 2 尚未推送，请先按第 2.4 节完全椭圆积分规范构建兼容接口与简易测试场），协助我完成以下开发：
1. 实现变投影（Variable Projection）解析-智能混合分级求解器：内层采用带自适应岭阻尼的闭式最小二乘秒求最优电流 Q*(θ)，外层采用连续实数域群智能优化同时搜索连续轴向坐标、贴合潜艇首尾流线轮廓的变半径包络 R(x) 以及指挥台围壳垂向偏置坐标 w_j，并融入条件数软约束；
2. 封装严格符合第 2.3 节交接契约的 `train_improved_vpees.m` 与 `predict_improved_vpees.m`，自动导出 `results/models/model_improved_vpees_case*.mat` 与 `coils_improved_vpees_case*.csv`；
3. 编写四级消融实验主脚本 `run_exp2_ablation.m`（M0->M1->M2->M3），生成消融定量指标表与高质量对比图表。
```

---

### 👤 组员 1：潜艇有限元正演建模与空间磁特性基准模块
* **归属目录**：`comsol/forward_submarine/`、`data/`

#### 1. 核心任务
独立包干**铁磁潜艇在地磁场作用下的三维静磁有限元正演建模、解析近似合理性校核、网格无关性验证、潜艇空间感应磁场规律分析**，并为全组提供高精度、零误差的标准多平面扰动磁场真值数据集。

#### 2. 具体怎么做
1. **搭建 COMSOL 6.3 潜艇薄壳约化场正演模型**：
   * 参照本地参考资料 `models.acdc.magnetic_signature_submarine.zh_CN (1).pdf` 第 6–10 页：在 `AC/DC > 磁场，无电流 (mfnc)` 稳态接口下导入内置潜艇几何 `magnetic_signature_submarine_geom_sequence.mphbin`；
   * **关键几何中心核查**：在 COMSOL 中测量潜艇首尾顶点与龙骨中线的 $X,Y,Z$ 坐标范围，若几何中心未对齐原点 $(0,0,0)$，通过平移操作或记录偏移量使主艇身中心对齐 $(0,0,0)$（即 $x \in [-16, 16]\text{ m}$），并将首尾、艇身半径与围壳高度实测坐标写入 `comsol/forward_submarine/geometry_note.md`；
   * 设置船壳相对磁导率 $\mu_r = 700$，施加二维切向投影 **“磁屏蔽”边界条件（厚度 $d_s = 0.05\text{ m}$）**，求解模式设为 **“约化场（Reduced Field）”**（推荐采用二次或三次磁标势离散单元）。
2. **开展网格无关性验证与椭球壳解析近似校核**：
   * 在 `case1` 下依次切换“较粗化、常规、细化、较细化”四档网格，记录自由度数、计算时间与下方 $(0,0,-15\text{ m})$ 特征点场强，形成网格无关性收敛表；
   * 参考本地文献《地磁模拟法测量舰船感应磁场的数值模拟_王锴松.pdf》第 4 页式 (9)–(11)，在 `comsol/forward_submarine/verify_ellipsoid_shell.m` 中编写一段同长径比铁磁空心旋转椭球壳的解析感应磁场计算脚本，与 COMSOL 潜艇远近场轴线数据做对比，揭示远场一致性与近场指挥台围壳引起的非对称特征。
3. **利用参数化扫描批量导出 15 份标准 `.csv` 真值**：
   * 在 COMSOL 中对背景磁场 $\vec{H}_b = \vec{B}_{\text{ext}} / \mu_0$ 设置参数化扫描（一次性跑完 `case1`, `case2`, `case3`）；
   * 在“结果 $\rightarrow$ 导出 $\rightarrow$ 数据”中，直接导出约化磁感应强度表达式 **`mu0_const * mfnc.redHx`**、**`mu0_const * mfnc.redHy`**、**`mu0_const * mfnc.redHz`**（严禁导出总场再手动相减，避免浮点精度损失！），采样网格设为规则网格 $x \in [-40:2:40], y \in [-40:2:40]$，导出 $z \in \{-15, -10, -20, -30, +15\}\text{ m}$ 共 15 个文件并清洗为第 2.2 节标准 6 列 `.csv`。

#### 3. 交接的产物
- **交接给组员 2、组长、组员 3、组员 4**：
  1. 潜艇精确几何包络尺寸与网格收敛报告：`comsol/forward_submarine/geometry_note.md`；
  2. 全套 15 份标准扰动磁场真值文件：`data/sub_case{1,2,3}_z{-15,-10,-20,-30,+15}.csv`（每份 1681 个点，通过无 `NaN`、量级与散度自检）；
- **交接至仓库与全组统稿**：
  3. 清除网格与解之后的轻量级正演模型 `comsol/forward_submarine/submarine_forward_clean.mph`（$<5\text{ MB}$）及椭球壳解析核对脚本 `verify_ellipsoid_shell.m`；
  4. 潜艇表面切向磁通密度、三维约化磁场磁力线、磁标势切面高清渲染图（`results/figures/forward_fem/`）；
  5. 论文独立核心章节 `paper/sec_forward_fem.md`（或 `.tex`）：《铁磁潜艇三维有限元正演建模、网格验证与空间感应磁场特性分析》（并在统稿阶段结合调研报告协助起草第 1 章绪论背景初稿）。

#### 4. 🤖 复制给 AI Agent 的启动 Prompt（组员 1 专用）
```text
请先完整阅读本仓库根目录下的 `AGENTS.md` 与 `五人团队分工与Agent辅助开发指南.md`，并查阅本地参考资料 `课程论文参考资料/Jc磁场模型与仿真/models.acdc.magnetic_signature_submarine.zh_CN (1).pdf` 与 `地磁模拟法测量舰船感应磁场的数值模拟_王锴松.pdf`。我是【组员 1：潜艇有限元正演建模与空间磁特性基准模块】，负责 `comsol/forward_submarine/` 与 `data/`。
请协助我推进以下任务：
1. 生成一份 COMSOL 6.3 潜艇模型搭建、几何中心原点对齐校准、网格无关性实验及三种地磁工况（case1/case2/case3）参数化扫描与 `mu0_const*mfnc.redHx/y/z` 规则网格导出的精确操作清单；
2. 在 `comsol/forward_submarine/` 下帮我编写：(a) 数据清洗与物理质检脚本 `process_comsol_exports.m`，将 COMSOL 导出的原始文本一键转化为严格满足第 2.2 节 6 列表头契约的 `data/sub_case*_z*.csv` 并自动校验点数、单位量级与对称性；(b) 同尺寸铁磁空心旋转椭球壳解析磁场对比脚本 `verify_ellipsoid_shell.m`，用于和 COMSOL 潜艇结果做理论-仿真互验及空间衰减幂律分析。
```

---

### 👤 组员 2：电性等效源基础电磁理论与顶刊基准算法复现模块
* **归属目录**：`src/common/`、`src/exp1_baseline_ees/`

#### 1. 核心任务
独立包干**三维三轴载流圆环正向电磁算子底座构建（含原论文式 4 符号笔误严格纠正与物理单元测试）**，以及 **2026《物理学报》（陈功轩等）增强型烟花算法（EFWA）与“由简入繁迭代 + 固定半径轴线分级寻优”基准模型的 1:1 复现**。

#### 2. 具体怎么做
1. **【最优先交付】构建 `src/common/` 高速电性源公共底座与测试场生成器**：
   * `biot_savart_loop.m`：基于局部柱坐标与第一、二类完全椭圆积分 `ellipke` 编写向量化正向算子，支持同时计算 $N$ 个任意中心 $(u_j,v_j,w_j)$、任意半径 $R_j$、三轴朝向（`'X'|'Y'|'Z'`）的圆环在 $M$ 个场点产生的单位电流核矩阵 $A$（$3M\times N$）及合成磁场 `[Bx, By, Bz]`；
   * `test_common_operators.m`：编写三项严格物理单元测试——① 与第 2.4 节修正后的 `[0, 2*pi]` 数值积分逐点对比相对误差 $<10^{-12}$；② 在远场 $r=100R$ 处与等效磁偶极子 $\vec{m}=I\pi R^2 \vec{n}$ 解析场对比误差 $<10^{-4}$；③ 中心差分验证自由空间 $\nabla\cdot\vec{B} \approx 0$；
   * `calc_error_metrics.m` 与 `generate_mock_data.m`：实现第 2.4 节统一误差/条件数计算函数，以及在组员 1 真实数据到位前供全组零等待联调的合成潜艇测试场 `.csv` 生成器。
2. **完整实现增强型烟花算法（EFWA）与原论文分级迭代建模（`src/exp1_baseline_ees/`）**：
   * 参照陈功轩（2026）第 2.2 节与第 3.2 节，编写 `efwa_optimizer.m`（爆炸半径 $A_i$、火花数截断 $S_i$、爆炸火花、越界随机重置、动态高斯变异火花、精英保留 + 锦标赛选择）；
   * 实现固定半径 $R=2.5\text{ m}$、圆心位于中轴线 $y=0, z=0$、轴向 $1\text{ m}$ 整数步长下的位置-电流分级寻优，以及从第 1 代（X、Y、Z 各 1 环）开始依据电流贡献与残差分布自动增删演化至第 4～6 代的迭代建模主流程。
3. **完成多工况顶刊对标复现**：
   * 在 `case1`、`case2`、`case3` 的 $z=-15\text{ m}$ 主建模面上完成各代演化反演，输出每一代圆环位置、电流与适应度演化表（对标原论文表 1、表 2 及 $<5\%$ 建模相对误差），绘制逐代三维矢量逼近过程图。

#### 3. 交接的产物
- **优先交接给组长 & 组员 4**：
  1. `src/common/` 公共底座四件套：`biot_savart_loop.m`、`calc_error_metrics.m`、`generate_mock_data.m`、`test_common_operators.m`（全部通过单元测试）；
- **交接给组员 4**：
  2. 标准训练与预测函数：`src/exp1_baseline_ees/train_baseline_ees.m`、`predict_baseline_ees.m`（严格符合第 2.3 节签名）；
  3. 预训练基准模型包与线圈表：`results/models/model_baseline_ees_case{1,2,3}.mat`、`coils_baseline_ees_case{1,2,3}.csv`；
- **交接至全组统稿**：
  4. 各代迭代演化参数表与逐代磁场重构演化图（`results/figures/exp1_baseline/`）；
  5. 论文独立核心章节 `paper/sec_baseline_ees.md`（或 `.tex`）：《电性等效源物理建模理论（含三轴圆环椭圆积分推导与散度校验）及基于分级烟花算法的基准迭代反演》。

#### 4. 🤖 复制给 AI Agent 的启动 Prompt（组员 2 专用）
```text
请先完整阅读本仓库根目录下的 `AGENTS.md` 与 `五人团队分工与Agent辅助开发指南.md`，并精读本地参考论文 `课程论文参考资料/Jc磁场模型与仿真/一种面向应用的电性等效源舰船磁场建模方法_陈功轩.pdf` 第 2~4 节（特别注意分工指南第 2.4 节关于原文式(4) Bz 多余负号的勘误！）。我是【组员 2：电性等效源基础电磁理论与顶刊基准算法复现模块】，负责 `src/common/` 与 `src/exp1_baseline_ees/`。
请按先后顺序帮我完成：
1. 优先构建 `src/common/` 公共底座：实现基于完全椭圆积分 `ellipke` 的高速向量化 `biot_savart_loop.m`、统一指标函数 `calc_error_metrics.m`、合成测试数据生成器 `generate_mock_data.m` 以及验证数值积分一致性、远场偶极退化与散度为零的 `test_common_operators.m`，立即运行测试通过；
2. 在 `src/exp1_baseline_ees/` 中完整复现陈功轩(2026)的增强型烟花算法 (EFWA) 与由简入繁代数迭代分级建模框架，封装符合第 2.3 节契约的 `train_baseline_ees.m` 与 `predict_baseline_ees.m`，导出标准 `.mat` 模型、线圈 `.csv` 参数表及逐代演化逼近对比图。
```

---

### 👤 组员 3：传统磁性等效源（偶极子 & 椭球混合模型）与病态抑制模块
* **归属目录**：`src/exp3_magnetic_dipole/`

#### 1. 核心任务
独立代表“传统磁性等效源技术路线（融合选题 A7）”，包干**磁偶极子阵列与均匀磁化旋转椭球体混合模型正向推导、反演超定方程奇异值病态过拟合数学机理剖析，以及普通最小二乘（OLS）、Tikhonov L 曲线正则化、多目标粒子群（MOPSO）三种求解器的实现与分析**。

#### 2. 具体怎么做
1. **构建磁性混合等效源正向核矩阵算子**：
   * 参照本地参考论文《多目标优化的舰船磁场建模方法_戴忠华.pdf》第 2.1 节与《磁偶极子阵列模型的适用性研究与优化分析_刘芙妍.pdf》，在 `src/exp3_magnetic_dipole/` 下编写：
     * `dipole_array_kernel.m`：计算 $N$ 个空间磁偶极子在 $M$ 个场点产生的 $3M \times 3N$ 系数矩阵（严格采用 SI 单位制，乘上 $\mu_0 / 4\pi$ 使磁感应强度单位为 `T`！）；
     * `ellipsoid_kernel.m`：计算位于原点的均匀磁化旋转椭球体（长轴 $L=32\text{ m}$、短轴 $W=5\text{ m}$）的 $3M \times 3$ 宏观磁场系数矩阵（务必用远场退化检验公式角标无误），与偶极子矩阵拼接构成混合模型方程 $\vec{B} = F\vec{M}$。
2. **定量揭示传统线性反演的“不适定（Ill-posed）病态灾难”**：
   * 令中轴线均匀排布的磁偶极子数量 $N$ 从 $3$ 逐步加密至 $25$，对核矩阵 $F$ 执行奇异值分解（SVD）；
   * 绘制归一化奇异值衰减谱 $\sigma_k/\sigma_1$ 与条件数 $\text{Cond}(F)$ 随 $N$ 的指数爆炸曲线，以及叠加微弱噪声（$\pm 1\text{ nT}$）后普通最小二乘解（OLS）磁矩正负剧烈震荡、外推误差崩溃的现象图，从数学根源上阐明传统磁性源为何极易陷入病态陷阱。
3. **实现两类主流抗病态改进求解器并提取代表模型**：
   * **Tikhonov 正则化求解器（L 曲线法）**：求解 $\min \|F\vec{M}-\vec{B}_{\text{meas}}\|_2^2 + \lambda^2\|\vec{M}\|_2^2$，利用 L 曲线最大曲率点（或辅助准则 $\min(\lg\|F\vec{M}-\vec{B}\|_2 + \lg\|\vec{M}\|_2)$）自动确定最优正则化因子 $\lambda^*$；
   * **多目标优化求解器（MOPSO / NSGA-II）**：以拟合相对误差 $f_1$ 与矩阵条件数 $f_2 = \text{Cond}(F)$ 为双冲突目标，优化磁偶极子个数与空间位置分布，绘出 **Pareto 最优前沿曲线** 并按精度阈值准则选出最优折中模型。

#### 3. 交接的产物
- **交接给组员 4**：
  1. 严格符合第 2.3 节签名的训练与预测接口：`src/exp3_magnetic_dipole/train_magnetic_hybrid.m`（支持 `opts.solver = 'ols' | 'tikhonov' | 'mopso'`）、`predict_magnetic_hybrid.m`；
  2. 在 `case1/2/3` 上训练好的代表性磁性源模型包：`results/models/model_magnetic_ols_case{1,2,3}.mat`、`model_magnetic_tikhonov_case{1,2,3}.mat`、`model_magnetic_mopso_case{1,2,3}.mat`；
- **交接至全组统稿**：
  3. 偶极子数量 $N$ 敏感性与病态条件数演化数据表、核矩阵奇异值谱对比图、Tikhonov L 曲线图与 MOPSO 帕累托前沿图（`results/figures/exp3_magnetic/`）；
  4. 论文独立核心章节 `paper/sec_magnetic_hybrid.md`（或 `.tex`）：《传统磁偶极子与旋转椭球混合等效源建模、病态机理剖析及正则化/多目标求解》。

#### 4. 🤖 复制给 AI Agent 的启动 Prompt（组员 3 专用）
```text
请先完整阅读本仓库根目录下的 `AGENTS.md` 与 `五人团队分工与Agent辅助开发指南.md`，并查阅本地参考论文 `课程论文参考资料/Jc磁场模型与仿真/多目标优化的舰船磁场建模方法_戴忠华.pdf` 与 `磁偶极子阵列模型的适用性研究与优化分析_刘芙妍.pdf`。我是【组员 3：传统磁性等效源与病态抑制模块】，开发目录为 `src/exp3_magnetic_dipole/`。
请协助我完成以下开发：
1. 严格使用 SI 国际单位制（长度 m、磁感应强度 T），编写三维磁偶极子阵列核矩阵与均匀磁化旋转椭球体（L=32m, W=5m）混合模型核矩阵算子，并通过数值单元测试核对公式无误；
2. 编写病态机理实验脚本：扫描偶极子数量 N=3..25，计算核矩阵奇异值衰减谱与条件数 Cond(F)，量化展示普通最小二乘 (OLS) 在微弱噪声下的过拟合崩溃机理；
3. 实现 Tikhonov 正则化（L 曲线自动选参）与多目标粒子群/NSGA-II（同时优化拟合误差 f1 与条件数 f2 求 Pareto 前沿）两类抗病态求解器，并按第 2.3 节契约封装 `train_magnetic_hybrid.m` 与 `predict_magnetic_hybrid.m`，导出 `results/models/model_magnetic_*_case*.mat` 及本模块全套机理图表。
```

---

### 👤 组员 4：多维工程工况横向评测与 COMSOL 等效线圈物理回代验证模块
* **归属目录**：`src/exp4_cross_eval/`、`comsol/backcheck_coils/`（并配合组长整合 `main_run_all.m`）

#### 1. 核心任务
作为全组三大模型（基准电性源、改进型 VP-EES 电性源、传统磁性混合源）的**“独立裁判官与工程闭环验证官”**，独立包干**三大恶劣工程工况（强噪声干扰、全空间远近场与高空双向外推、消磁站稀疏航迹测线）下的统一横向对比测试与出版级总对比图绘制**，并在 COMSOL `mf`（含电流磁场）接口中将反演出的电流环建成**真实三维通电线圈阵列进行物理场回代验证**。

#### 2. 具体怎么做
1. **【早期零等待先行】搭建 COMSOL `mf` 三维通电圆环物理回代仿真模型（`comsol/backcheck_coils/`）**：
   * **无需等待队友跑完代码**：第一天即可直接使用陈功轩（2026）原论文表 1 已公开的 1 号潜艇第 4 代 5 个圆环参数（半径 $2.5\text{ m}$；X 环位于 $x=-8\text{ m}, I=-79.03\text{ A}$；4 个 Z 环位于 $x=-11,-4,4,11\text{ m}$，电流分别为 $-552.4, -548.09, -642.13, -337.06\text{ A}$）在 COMSOL `AC/DC > 磁场 (mf)` 中建立三维参数化圆环模型，给各圆环施加 **“边电流（Edge Current）”**，跑通三维空间磁场仿真！
   * 待组长与组员 2 交付最优 `coils_improved_vpees_case*.csv` 后，只需更新圆环参数表即可输出最终的**“真实铁磁潜艇扰动场（组员1） vs 反演等效通电线圈物理场（组员4）”**三维磁力线、$z=-15\text{ m}$ 切面云图与龙骨测线逐点重合对比图，在有限元物理层面铁证“电性等效源建模即得物理模拟/消磁线圈”的核心工程价值！
2. **构建 MATLAB 多维工程极限横向评测台（`src/exp4_cross_eval/`）**：
   * 固定全局随机种子 `rng(2026)`，统一调用三大模块的 `train_*` 与 `predict_*` 接口（前期用 Mock 模型调通流水线，交接后一键跑出真实对比），完成三组硬核工程评测：
     * **实验 A（测量噪声鲁棒性盲测）**：在 $z=-15\text{ m}$ 建模面真值上叠加幅值 $\eta \in \{0, 0.5, 1, 2, 5, 10\}\ \text{nT}$ 的随机测量噪声重新训练各模型，评估各模型在建模面与外推面对无噪真值的 `RE` 退化曲线；
     * **实验 B（全空间双向与高空跨平面外推盲测）**：检验仅用 $z=-15\text{ m}$ 单平面建模后，向近场浅水区（$z=-10\text{ m}$）、深水远场区（$z=-20, -30\text{ m}$）及潜艇正上方航空磁探区（$z=+15\text{ m}$，检验围壳非对称外推能力！）的三维场重构精度与空间残差分布；
     * **实验 C（消磁站稀疏纵向航迹采样盲测）**：模拟真实水下消磁站仅在海底布设 3 条纵向传感器阵列（取 $y \in \{-10, 0, +10\}\text{ m}$ 共 $3\times 41 = 123$ 个测点训练，在全平面 1681 点考核），对比各模型在小样本稀疏观测下的泛化稳健性。
3. **输出统一学术配色的横向对比总图与汇总三线表**：
   * 绘制三维平面磁场模值伪彩+红色三维矢量锥对比图、四模型并排空间残差热力图（统一 Colorbar）、抗噪退化折线图、跨深度外推柱状图及综合性能三线表 `results/tables/cross_eval_master_table.csv`。

#### 3. 交接的产物
- **交接至仓库与全组统稿**：
  1. 横向评测主程序 `src/exp4_cross_eval/run_cross_evaluation.m` 与横向对比学术绘图脚本集；
  2. 清除网格与解之后的轻量级通电线圈回代模型 `comsol/backcheck_coils/ees_coil_backcheck_clean.mph`（$<5\text{ MB}$）及回代误差核验表；
  3. 跨模型综合性能汇总总表 `results/tables/cross_eval_master_table.csv` 与全套横向对比高清矢量图（`results/figures/exp4_cross_eval/`）；
  4. 论文独立核心章节 `paper/sec_cross_eval_and_backcheck.md`（或 `.tex`）：《电性/磁性等效源多维工程工况横向对比评测与等效通电线圈有限元物理回代验证》（并在统稿阶段配合组长完成第 6 章结论、根目录一键验收脚本 `main_run_all.m` 与《程序运行说明》）。

#### 4. 🤖 复制给 AI Agent 的启动 Prompt（组员 4 专用）
```text
请先完整阅读本仓库根目录下的 `AGENTS.md` 与 `五人团队分工与Agent辅助开发指南.md`，并参考本地论文 `课程论文参考资料/Jc磁场模型与仿真/一种面向应用的电性等效源舰船磁场建模方法_陈功轩.pdf` 第 5 节与表 1~表 3。我是【组员 4：多维工程工况横向评测与 COMSOL 等效线圈物理回代验证模块】，负责 `src/exp4_cross_eval/` 与 `comsol/backcheck_coils/`。
请帮我按零等待模式同步启动以下两项工作：
1. 在 `src/exp4_cross_eval/` 下基于第 2.3 节标准 `train_*` / `predict_*` 接口契约，编写统一横向评测框架 `run_cross_evaluation.m`（固定随机种子 `rng(2026)`，涵盖 0~10 nT 多梯度抗噪测试、z=-10/-20/-30/+15 m 全空间跨平面外推测试、以及 3 条纵向航迹 123 点稀疏采样测试）与出版级横向对比绘图库（三维平面模值+红色矢量箭头图、统一色标多模型空间残差热力图、抗噪与外推对比曲线），并用桩函数/Mock数据先行验证全套图表生成；
2. 为我生成一份在 COMSOL 6.3 `AC/DC > 磁场 (mf)` 模块中导入 `coils_*.csv`（前期先用陈功轩论文表 1 第 4 代 5 个圆环参数先行验证）建立三维边电流圆环阵列、导出切片场与组员 1 铁磁潜艇真值场做物理回代定量误差对比的操作指南与数据比对脚本。
```

---

## 四、最后“五人共同统稿”拼装规范与章节映射表

为避免最后合稿时出现“公式字母打架、图风五花八门”，全组在日常开发和撰写各自章节时统一遵守以下约定，最后五人合拢只需半天即可高质量定稿：

### 4.1 课程论文 7 大标准章节与五人成果拼装映射

| 论文标准章节（对照课程要求） | 具体内容构成 | 执笔与统稿分工 |
| :--- | :--- | :--- |
| **1. 简介** | 舰艇磁隐身与磁探测背景、有限元/磁性源/电性源研究现状、本文技术路线与三大核心贡献 | 组员 1 起草背景综述初稿 + **组长**提炼创新贡献并统合 |
| **2. 理论分析与计算模型** | **2.1** 电性等效源三轴圆环理论与椭圆积分算子（含原文勘误推导）<br/>**2.2** 改进型变投影分级消元与三维流线包络/围壳偏置模型<br/>**2.3** 旋转椭球-磁偶极子混合模型与反演矩阵奇异值病态机理 | **2.1 组员 2**<br/>**2.2 组长**<br/>**2.3 组员 3** |
| **3. 运用 MATLAB 进行计算及代码** | 整体代码工程架构、增强烟花算法（EFWA）、变投影连续寻优（VP-EES）、Tikhonov L 曲线与 MOPSO 关键算法流程及核心算子代码解析 | **组员 2、组长、组员 3** 各供本算法小节 + **组长/组员 4** 整合总入口 `main_run_all.m` |
| **4. 结果分析** | **4.1** 基准电性源逐代演化复现与改进型 VP-EES 四级消融实验分析<br/>**4.2** 磁性混合源病态特征分析<br/>**4.3** 三大模型抗噪鲁棒性、跨深度/高空外推与稀疏航迹横向对比 | **4.1 组员 2 + 组长**<br/>**4.2 组员 3**<br/>**4.3 组员 4** |
| **5. 仿真软件仿真磁场及结果对比分析** | **5.1** COMSOL 铁磁潜艇薄壳约化场正演建模、网格无关性验证与椭球解析互验<br/>**5.2** 反演等效通电圆环阵列的 COMSOL `mf` 物理场回代仿真及与潜艇真值三维场对比 | **5.1 组员 1**<br/>**5.2 组员 4** |
| **6. 结论 & 7. 参考文献** | 核心定量结论凝练、工程应用展望、规范参考文献列表，以及配套提交的《程序运行说明》 | **组员 4** 汇总核心对比数据 + **组长**牵头五人联席审校定稿 |

### 4.2 全文统一符号与作图三条微约定（从源头消灭返工）
1. **数学符号统一**：场点坐标统一用 $\vec{r}_i = (x_i, y_i, z_i)$（$i=1,\dots,M$）；等效源中心坐标统一用 $(u_j, v_j, w_j)$（$j=1,\dots,N$）；电性源核矩阵记为 $A$、电流向量记为 $\vec{Q}$；磁性源核矩阵记为 $F$、磁矩向量记为 $\vec{M}$；真值场、含噪测量场、模型计算场统一记为 $\vec{B}_{\text{true}}, \vec{B}_{\text{meas}}, \vec{B}_{\text{calc}}$。
2. **图片导出双格式**：所有 MATLAB 图表统一设置白色背景（`'Color','w'`）、字号不小于 `11 pt`，同时保存一份矢量图 `.pdf`（插入论文无限放大不糊）和一份 `300 dpi` `.png`（方便 Markdown 预览与 PPT 展示）到 `results/figures/` 对应子目录。
3. **Git 干净提交**：各自在所属文件夹下开发提交，每次开工前 `git pull --rebase origin main`；提交 `.mph` 前务必清除所有网格与解（控制单文件 $<5\text{ MB}$）。
