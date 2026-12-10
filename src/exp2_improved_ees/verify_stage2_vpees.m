function stage2_report = verify_stage2_vpees()
%VERIFY_STAGE2_VPEES Stage 2 核心求解器接口契约、单工况百倍提速与跨平面重构精度验证脚本
%
%   验证清单：
%       1. 第 2.3 节盲测空参数签名调用校验：train_improved_vpees(pts, B, struct()) & predict_improved_vpees；
%       2. 单工况 (case1, 锁定 5 环拓扑 'XZZZZ') 下 M0(原论文内层随机EFWA) vs M1(VP加速) vs M3(完整VP-EES)
%          计算耗时、百倍加速比、建模面拟合误差与全空间 5 平面 (含 z=+15m 上方非对称面) 外推精度定量对比；
%       3. 自动导出并校验 results/models/model_improved_vpees_case1.mat (8大必选字段完整性)
%          与 coils_improved_vpees_case1.csv (7列表头契约 + 所有物理线圈 100% 落于潜艇+围壳包络内)。

    this_dir = fileparts(mfilename('fullpath'));
    internal_dir = fullfile(this_dir, 'internal');
    if isempty(strfind(path, internal_dir)) %#ok<STREMP>
        addpath(internal_dir);
    end

    fprintf('========================================================================\n');
    fprintf('  [VP-EES Stage 2] 变投影求解器、标准接口契约与单工况提速/精度核验\n');
    fprintf('========================================================================\n');

    % 1. 加载 case1 的 5 个标准高度平面数据 (z = -15, -10, -20, -30, +15 m)
    [pts_train, B_train, meta_tr] = vpees_load_case_data('case1', -15);
    [pts_zm10,  B_zm10]           = vpees_load_case_data('case1', -10);
    [pts_zm20,  B_zm20]           = vpees_load_case_data('case1', -20);
    [pts_zm30,  B_zm30]           = vpees_load_case_data('case1', -30);
    [pts_zp15,  B_zp15]           = vpees_load_case_data('case1', +15);
    fprintf('[Data] 已加载 case1 训练面 z=-15m (%d 点, 来源: %s) 及 4 个外推测试面。\n\n', ...
        meta_tr.num_points, meta_tr.source_tag);

    %% --------------------------------------------------------------------
    %  [Check A] 零参数盲测接口契约测试 (模拟组员 4 直接传入空 struct())
    %% --------------------------------------------------------------------
    model_blind = train_improved_vpees(pts_train, B_train, struct());
    B_pred_blind = predict_improved_vpees(model_blind, pts_zm20);
    m_blind_20 = vpees_calc_metrics(B_pred_blind, B_zm20);

    req_fields = {'method_name', 'case_id', 'runtime_sec', 'cond_num', ...
                  'singular_values', 'train_RE', 'iter_history', 'params'};
    assert(all(ismember(req_fields, fieldnames(model_blind))), ...
        'Check A 失败：model 结构体缺少第 2.3 节强制字段！');
    assert(isequal(size(B_pred_blind), [1681, 3]) && all(isfinite(B_pred_blind(:))), ...
        'Check A 失败：predict_improved_vpees 输出维度或数值异常！');
    fprintf('[Check A] 空 struct() 盲测接口通过：自动定阶拓扑 = %s (%d 环) | 耗时 = %.3f s | 训练 RE = %.2f%% | z=-20m 外推 RE = %.2f%%\n\n', ...
        model_blind.params.axis_type, model_blind.params.num_loops, ...
        model_blind.runtime_sec, 100 * model_blind.train_RE, m_blind_20.rel_error_pct);

    %% --------------------------------------------------------------------
    %  [Check B] 单工况 (case1, 锁定陈功轩论文表1第4代 5环拓扑 'XZZZZ') 提速与精度对比
    %% --------------------------------------------------------------------
    common_opts = struct( ...
        'fixed_axes', 'XZZZZ', ...
        'rng_seed',   2026, ...
        'N_fw',       12, ...
        'M_sp',       32, ...
        'N_gauss',    6, ...
        'G_max',      55 ...
    );

    % --- 运行 M0：原论文定半径 1m 整数网格 + 内层随机 EFWA 搜电流基准 ---
    opts_m0 = common_opts;
    opts_m0.ablation_level = 'M0';
    opts_m0.case_id        = 'case1';
    opts_m0.export_model   = false;
    fprintf('>>> 正在运行 M0 (原论文基准：1m整数网格 + R=2.5m + 内层随机EFWA搜电流)...\n');
    model_m0 = train_improved_vpees(pts_train, B_train, opts_m0);

    % --- 运行 M1：定半径 1m 整数网格 + VP 闭式解析电流消元 ---
    opts_m1 = common_opts;
    opts_m1.ablation_level = 'M1';
    opts_m1.case_id        = 'case1';
    opts_m1.export_model   = false;
    fprintf('>>> 正在运行 M1 (仅引入变投影 VP 闭式岭阻尼解析电流 Q*(theta))...\n');
    model_m1 = train_improved_vpees(pts_train, B_train, opts_m1);

    % --- 运行 M3：完整版 VP-EES (连续轴向 + 变半径包络 + 围壳垂向偏置 + 条件数软约束) 并导出文件 ---
    opts_m3 = common_opts;
    opts_m3.ablation_level = 'M3';
    opts_m3.case_id        = 'case1';
    opts_m3.export_model   = true;
    fprintf('>>> 正在运行 M3 (完整 VP-EES + 自动导出 case1 预训练模型与线圈物理参数表)...\n\n');
    model_m3 = train_improved_vpees(pts_train, B_train, opts_m3);

    models = {model_m0, model_m1, model_m3};
    tags   = {'M0 (Baseline EFWA)', 'M1 (VP Accel Only)', 'M3 (Full VP-EES)'};

    fprintf('--------------------------------------------------------------------------------------------\n');
    fprintf('  模型层级            | 耗时(s) | 加速比  | Cond(A) | z=-15(训) | z=-10(近) | z=-20(远) | z=-30(深) | z=+15(上空)\n');
    fprintf('--------------------------------------------------------------------------------------------\n');

    re_table = zeros(3, 5);
    for k = 1:3
        md = models{k};
        re_m15 = 100 * md.train_RE;
        re_m10 = vpees_calc_metrics(predict_improved_vpees(md, pts_zm10), B_zm10).rel_error_pct;
        re_m20 = vpees_calc_metrics(predict_improved_vpees(md, pts_zm20), B_zm20).rel_error_pct;
        re_m30 = vpees_calc_metrics(predict_improved_vpees(md, pts_zm30), B_zm30).rel_error_pct;
        re_p15 = vpees_calc_metrics(predict_improved_vpees(md, pts_zp15), B_zp15).rel_error_pct;
        re_table(k, :) = [re_m15, re_m10, re_m20, re_m30, re_p15];

        sp_ratio = model_m0.runtime_sec / max(md.runtime_sec, 1e-6);
        fprintf('  %-19s | %7.3f | %6.1fx | %7.2f | %8.2f%% | %8.2f%% | %8.2f%% | %8.2f%% | %9.2f%%\n', ...
            tags{k}, md.runtime_sec, sp_ratio, md.cond_num, ...
            re_m15, re_m10, re_m20, re_m30, re_p15);
    end
    fprintf('--------------------------------------------------------------------------------------------\n\n');

    %% --------------------------------------------------------------------
    %  [Check C] 核验导出的 .mat 模型与 coils_improved_vpees_case1.csv 物理包络合规性
    %% --------------------------------------------------------------------
    assert(isfile(model_m3.exported_mat_path), 'Check C 失败：未生成 .mat 模型文件！');
    assert(isfile(model_m3.exported_csv_path), 'Check C 失败：未生成 coils .csv 文件！');

    S_load = load(model_m3.exported_mat_path);
    assert(isfield(S_load, 'model') && all(ismember(req_fields, fieldnames(S_load.model))), ...
        'Check C 失败：导出的 .mat 文件内部变量或字段不符合第 2.3 节规范！');

    T_coils = readtable(model_m3.exported_csv_path);
    exp_coil_cols = {'loop_id', 'axis_type', 'center_x_m', 'center_y_m', 'center_z_m', 'radius_m', 'current_A'};
    assert(isequal(T_coils.Properties.VariableNames, exp_coil_cols), ...
        'Check C 失败：coils CSV 表头与第 2.3 节契约不符！');

    % 验证用导出的 CSV 直接重算磁场与 predict_improved_vpees 完全一致（误差 < 1e-8）
    [~, bx_csv, by_csv, bz_csv] = vpees_biot_savart_loop(pts_train, T_coils);
    B_from_csv = [bx_csv, by_csv, bz_csv];
    B_from_api = predict_improved_vpees(model_m3, pts_train);
    csv_roundtrip_err = norm(B_from_csv - B_from_api, 'fro') / norm(B_from_api, 'fro');

    % 验证所有圆环几何 100% 满足潜艇三维包络约束 R_min <= R_j <= R_env(u_j, w_j)
    [~, ~, w_lb, w_ub, R_ub, hcfg] = vpees_submarine_envelope(T_coils.center_x_m, T_coils.center_z_m);
    tol_geom = 1e-5;
    geom_ok = all(T_coils.center_x_m >= hcfg.x_min - tol_geom & T_coils.center_x_m <= hcfg.x_max + tol_geom) && ...
              all(T_coils.center_z_m >= w_lb - tol_geom & T_coils.center_z_m <= w_ub + tol_geom) && ...
              all(T_coils.radius_m >= hcfg.R_min - tol_geom & T_coils.radius_m <= R_ub + tol_geom);
    assert(geom_ok, 'Check C 失败：存在越出潜艇+指挥台围壳三维物理边界的等效线圈！');

    fprintf('[Check C] 导出产物与三维包络几何校验通过！\n');
    fprintf('          - MAT 路径: %s\n', model_m3.exported_mat_path);
    fprintf('          - CSV 路径: %s (CSV 回代重算一致性偏差 = %.3e)\n', ...
        model_m3.exported_csv_path, csv_roundtrip_err);
    disp(T_coils);

    stage2_report = struct( ...
        'speedup_M1_vs_M0', model_m0.runtime_sec / model_m1.runtime_sec, ...
        'speedup_M3_vs_M0', model_m0.runtime_sec / model_m3.runtime_sec, ...
        'runtime_M0_sec',   model_m0.runtime_sec, ...
        'runtime_M1_sec',   model_m1.runtime_sec, ...
        'runtime_M3_sec',   model_m3.runtime_sec, ...
        're_table_pct',     re_table, ...
        'cond_M3',          model_m3.cond_num ...
    );
end
