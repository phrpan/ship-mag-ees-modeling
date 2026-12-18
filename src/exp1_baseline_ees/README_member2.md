# 组员 2：模型复现与实验说明

本目录提供固定 2.5 m 圆环的 EFWA 基准模型，及额外添加三个 80 m 大圆环的探索性扩展。后者仅作表达能力诊断，不满足基准几何约束。全部输入和输出使用 SI 单位。

先将本分支与含 `data/sub_case*.csv` 和 `src/exp2_improved_ees/vpees_biot_savart_loop.m` 的主分支代码集成。在仓库根目录的 MATLAB R2022b 运行：

```matlab
addpath('src/exp1_baseline_ees');
summary = run_augmented_experiment();
```

脚本用 2026 种子在 z=-15 m 训练，并测试另外四个高度；生成独立目录，避免覆盖历史结果。数据为 COMSOL 简化几何代理仿真，非完整 BeTSSi 真值。论文中详细列出结果和限制。

原基准可通过 `run_exp1_baseline('formal',struct('generations',10,'iterations',120))` 使用当前 `data/` 目录运行；历史命名 `formal` 指输入目录，并不意味着当前数据是正式真值，模型标记为 `comsol_proxy_simulation`。该命令会尝试向 `results/models/` 和 `results/figures/exp1_baseline/` 复制交接文件，并在同名文件存在时报错，已生成的独立运行目录会保留。
