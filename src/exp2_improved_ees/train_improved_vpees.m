function model = train_improved_vpees(pts_xyz, B_meas, opts)
%TRAIN_IMPROVED_VPEES 改进型电性等效源 (VP-EES) 变投影解析-智能混合分级反演训练主接口
%
%   model = train_improved_vpees(pts_xyz, B_meas, opts)
%
%   严格遵守《五人团队分工与Agent辅助开发指南.md》第 2.3 节模型交接契约：
%   输入参数：
%       pts_xyz - M x 3 测量场点三维坐标矩阵 [x, y, z] (单位: m，SI制)
%       B_meas  - M x 3 测量扰动磁感应强度矩阵 [Bx, By, Bz] (单位: T，SI制，已扣除背景地磁场)
%       opts    - 可选超参数配置结构体（传空 struct() 或省略时启用最优 M3 完整版默认配置）：
%                 * ablation_level : 'M3'(默认完整版) | 'M2' | 'M1' | 'M0'(原论文内层随机EFWA基准)
%                 * fixed_axes     : 指定圆环朝向序列 (如 'XZZZZ')；省略或为空时自动由 VP 残差增益定阶
%                 * max_loops      : 自动拓扑定阶最大圆环数 (默认 7)
%                 * case_id        : 工况标识 (如 'case1')；提供且为 M3 时默认自动落盘 .mat 与 coils .csv
%                 * export_model   : 逻辑值，是否强制导出 .mat 模型与 coils_*.csv 线圈物理参数表
%                 * output_dir     : 模型导出目录 (默认仓库 results/models/)
%                 * B_true         : (可选) M x 3 无噪真值场，用于在加噪盲测时同步记录真实 train_RE
%                 * lambda0        : 内层自适应岭阻尼因子 (默认 1e-8)
%                 * kappa_th       : 条件数对数铰链免罚阈值 (默认 50)
%                 * beta_kappa     : 条件数对数铰链软惩罚权重 (M2/M3 默认 1e-3，M0/M1 为 0)
%                 * rng_seed       : 随机种子 (默认 2026，函数退出时自动恢复外部 RNG 状态防干扰)
%                 * verbose        : 是否打印训练日志 (默认 false)
%
%   输出参数：
%       model   - 标准预训练模型结构体，完整包含第 2.3 节规定的 8 大核心字段：
%                 method_name, case_id, runtime_sec, cond_num, singular_values,
%                 train_RE, iter_history, params (以及辅助诊断字段 train_RRE, fitness_F 等)

    this_dir = fileparts(mfilename('fullpath'));
    internal_dir = fullfile(this_dir, 'internal');
    if isempty(strfind(path, internal_dir)) %#ok<STREMP>
        addpath(internal_dir);
    end

    if nargin < 2
        error('train_improved_vpees:InvalidInput', '至少需要输入 pts_xyz (Mx3) 与 B_meas (Mx3)。');
    end
    if nargin < 3 || isempty(opts)
        opts = struct();
    end

    pts_xyz = double(pts_xyz);
    B_meas  = double(B_meas);
    if size(pts_xyz, 2) ~= 3 || size(B_meas, 2) ~= 3 || size(pts_xyz, 1) ~= size(B_meas, 1)
        error('train_improved_vpees:DimMismatch', ...
            'pts_xyz (%dx%d) 与 B_meas (%dx%d) 必须均为 M x 3 矩阵。', ...
            size(pts_xyz, 1), size(pts_xyz, 2), size(B_meas, 1), size(B_meas, 2));
    end

    % 1. 解析默认配置
    cfg = parse_train_options(opts, this_dir);

    % 2. 局部锁定随机种子并注册退出恢复钩子（绝不污染组员 4 外部蒙特卡洛加噪随机数流）
    if ~isempty(cfg.rng_seed)
        prev_rng = rng;
        rng(cfg.rng_seed, 'twister');
        rng_guard = onCleanup(@() rng(prev_rng));
    end

    t_total = tic;

    % 3. 确定圆环朝向拓扑序列 (如 'XZZZZ', 'XXXXZZZ', 'XXXYYZZZ')
    if isempty(cfg.fixed_axes)
        axes_str = vpees_auto_topology(pts_xyz, B_meas, cfg.hull_cfg, cfg.max_loops);
    else
        axes_str = upper(char(cfg.fixed_axes(:).'));
    end
    N = numel(axes_str);
    axis_code = zeros(1, N);
    axis_code(axes_str == 'X') = 1;
    axis_code(axes_str == 'Y') = 2;
    axis_code(axes_str == 'Z') = 3;
    if any(axis_code == 0)
        error('train_improved_vpees:InvalidAxes', 'fixed_axes 仅允许包含 X, Y, Z 字符: %s', axes_str);
    end

    % 4. 组装变投影优化问题结构体 prob
    b_vec = B_meas(:);
    m1_grid_A = [];
    m1_u_vals = [];
    if strcmp(cfg.ablation_level, 'M1')
        m1_u_vals = (round(cfg.hull_cfg.x_min):round(cfg.hull_cfg.x_max)).';
        Ng = numel(m1_u_vals);
        grid_loops = struct( ...
            'center_xyz', [repmat(m1_u_vals, 3, 1), zeros(3 * Ng, 2)], ...
            'radius_m',   repmat(cfg.hull_cfg.R0, 3 * Ng, 1), ...
            'axis_code',  [ones(1, Ng), 2 * ones(1, Ng), 3 * ones(1, Ng)], ...
            'axis_type',  [repmat('X', 1, Ng), repmat('Y', 1, Ng), repmat('Z', 1, Ng)] ...
        );
        m1_grid_A = vpees_forward_kernel(pts_xyz, grid_loops);
    end

    prob = struct( ...
        'pts_xyz',        pts_xyz, ...
        'b_vec',          b_vec, ...
        'b_norm_sq',      max(sum(b_vec .^ 2), realmin), ...
        'num_loops',      N, ...
        'axis_type',      axes_str, ...
        'axis_code',      axis_code, ...
        'ablation_level', cfg.ablation_level, ...
        'hull_cfg',       cfg.hull_cfg, ...
        'lambda0',        cfg.lambda0, ...
        'kappa_th',       cfg.kappa_th, ...
        'beta_kappa',     cfg.beta_kappa, ...
        'm0_inner_cfg',   cfg.m0_inner_cfg, ...
        'm1_grid_A',      m1_grid_A, ...
        'm1_u_min',       round(cfg.hull_cfg.x_min), ...
        'm1_num_u',       numel(m1_u_vals) ...
    );

    % 5. 调用外层同源增强型烟花算法 (CEFWA) 求解最优几何与闭式电流
    [best_eval, ~, history] = vpees_cefwa_solver(prob, cfg.fwa_cfg);

    runtime_sec = toc(t_total);

    % 6. 计算最终训练面重构场与误差指标
    lp_opt = best_eval.loops;
    [A_opt, Bx_c, By_c, Bz_c] = vpees_forward_kernel(pts_xyz, lp_opt, lp_opt.current_A);
    B_calc = [Bx_c, By_c, Bz_c];

    meas_metrics = vpees_calc_metrics(B_calc, B_meas, A_opt);
    if ~isempty(cfg.B_true)
        true_metrics = vpees_calc_metrics(B_calc, double(cfg.B_true));
        train_RE_val = true_metrics.rel_error;
    else
        train_RE_val = meas_metrics.rel_error;
    end

    % 7. 封装严格符合第 2.3 节规范的 model 结构体
    axis_cell = cell(N, 1);
    for j = 1:N
        axis_cell{j} = axes_str(j);
    end

    params_struct = struct( ...
        'num_loops',      N, ...
        'axis_type',      axes_str, ...
        'axis_cell',      {axis_cell}, ...
        'center_xyz',     lp_opt.center_xyz, ...
        'radius_m',       lp_opt.radius_m(:), ...
        'current_A',      lp_opt.current_A(:), ...
        'ablation_level', cfg.ablation_level, ...
        'lambda0',        cfg.lambda0, ...
        'kappa_th',       cfg.kappa_th, ...
        'beta_kappa',     cfg.beta_kappa, ...
        'hull_cfg',       cfg.hull_cfg ...
    );

    model = struct();
    model.method_name     = cfg.method_name;
    model.case_id         = cfg.case_id;
    model.ablation_level  = cfg.ablation_level;
    model.runtime_sec     = runtime_sec;
    model.cond_num        = meas_metrics.cond_num;
    model.singular_values = meas_metrics.singular_values;
    model.train_RE        = train_RE_val;
    model.train_RRE       = meas_metrics.rel_error;
    model.fitness_F       = meas_metrics.fitness_F;
    model.rmse_nT         = meas_metrics.rmse_nT;
    model.iter_history    = history;
    model.params          = params_struct;

    if cfg.verbose
        fprintf('[VP-EES %s | %s] N=%d (%s) | 耗时=%.3f s | F=%.2f | RRE=%.2f%% | Cond(A)=%.2f\n', ...
            cfg.ablation_level, cfg.case_id, N, axes_str, runtime_sec, ...
            model.fitness_F, 100 * model.train_RRE, model.cond_num);
    end

    % 8. 自动导出预训练模型 .mat 与等效物理线圈参数表 coils_*.csv
    if cfg.export_model
        [mat_path, csv_path] = export_vpees_artifacts(model, cfg.output_dir, cfg.file_tag);
        model.exported_mat_path = mat_path;
        model.exported_csv_path = csv_path;
    end
end

%% ========================================================================
%  内部函数 1：超参数合并与消融层级默认配置
%% ========================================================================
function cfg = parse_train_options(opts, module_dir)
    repo_root = fileparts(fileparts(module_dir));

    cfg = struct();
    cfg.ablation_level = upper(get_opt(opts, 'ablation_level', 'M3'));
    cfg.method_name    = char(get_opt(opts, 'method_name', 'improved_vpees'));
    cfg.case_id        = char(get_opt(opts, 'case_id', 'custom'));
    cfg.fixed_axes     = get_opt(opts, 'fixed_axes', '');
    cfg.max_loops      = get_opt(opts, 'max_loops', 7);
    cfg.B_true         = get_opt(opts, 'B_true', []);
    cfg.rng_seed       = get_opt(opts, 'rng_seed', 2026);
    cfg.verbose        = logical(get_opt(opts, 'verbose', false));
    cfg.hull_cfg       = vpees_submarine_envelope();
    if isfield(opts, 'hull_cfg') && ~isempty(opts.hull_cfg)
        [~, ~, ~, ~, ~, cfg.hull_cfg] = vpees_submarine_envelope(0, 0, opts.hull_cfg);
    end

    cfg.lambda0  = get_opt(opts, 'lambda0', 1e-8);
    cfg.kappa_th = get_opt(opts, 'kappa_th', 50.0);

    % M0 / M1 默认不加条件数软惩罚 (beta_kappa = 0)，M2 / M3 默认开启 (1e-3)
    if strcmp(cfg.ablation_level, 'M0') || strcmp(cfg.ablation_level, 'M1')
        default_beta = 0.0;
    else
        default_beta = 1e-3;
    end
    cfg.beta_kappa = get_opt(opts, 'beta_kappa', default_beta);

    % 外层同源增强烟花算法 (CEFWA) 统一预算参数
    fwa_default = struct( ...
        'N_fw',         get_opt(opts, 'N_fw', 12), ...
        'M_sp',         get_opt(opts, 'M_sp', 32), ...
        'a_lim',        get_opt(opts, 'a_lim', 0.04), ...
        'b_lim',        get_opt(opts, 'b_lim', 0.80), ...
        'A_hat',        get_opt(opts, 'A_hat', 0.45), ...
        'A_min_init',   get_opt(opts, 'A_min_init', 0.08), ...
        'A_min_final',  get_opt(opts, 'A_min_final', 0.002), ...
        'N_gauss',      get_opt(opts, 'N_gauss', 6), ...
        'G_max',        get_opt(opts, 'G_max', 55), ...
        'local_polish', logical(get_opt(opts, 'local_polish', false)) ...
    );
    cfg.fwa_cfg = fwa_default;

    % M0 内层随机 EFWA 电流寻优默认参数（对齐陈功轩 2026 第 2.2 / 5.3 节 60 代收敛设置）
    m0_default = struct( ...
        'I_max',       get_opt(opts, 'm0_I_max', 8000.0), ...
        'N_fw',        get_opt(opts, 'm0_N_fw', 12), ...
        'M_sp',        get_opt(opts, 'm0_M_sp', 32), ...
        'a_lim',       0.04, ...
        'b_lim',       0.80, ...
        'A_hat_ratio', 0.45, ...
        'N_gauss',     6, ...
        'G_max',       get_opt(opts, 'm0_G_max', 60) ...
    );
    cfg.m0_inner_cfg = m0_default;

    % 导出控制：若显式传入 case_id (非 'custom') 且处于 M3 模式，默认自动落盘交接文件
    has_real_case = isfield(opts, 'case_id') && ~isempty(opts.case_id) && ...
                    ~strcmpi(opts.case_id, 'custom');
    default_export = has_real_case && strcmp(cfg.ablation_level, 'M3');
    cfg.export_model = logical(get_opt(opts, 'export_model', default_export));
    cfg.output_dir   = char(get_opt(opts, 'output_dir', fullfile(repo_root, 'results', 'models')));
    cfg.file_tag     = char(get_opt(opts, 'file_tag', sprintf('improved_vpees_%s', cfg.case_id)));
end

function val = get_opt(s, fname, def_val)
    if isfield(s, fname) && ~isempty(s.(fname))
        val = s.(fname);
    else
        val = def_val;
    end
end

%% ========================================================================
%  内部函数 2：严格按第 2.3 节契约导出 .mat 模型与 7 列物理线圈表 .csv
%% ========================================================================
function [mat_path, csv_path] = export_vpees_artifacts(model, out_dir, file_tag)
    if ~isfolder(out_dir)
        mkdir(out_dir);
    end

    mat_path = fullfile(out_dir, sprintf('model_%s.mat', file_tag));
    save(mat_path, 'model');

    csv_path = fullfile(out_dir, sprintf('coils_%s.csv', file_tag));
    fid = fopen(csv_path, 'w');
    if fid < 0
        error('train_improved_vpees:ExportError', '无法创建线圈参数 CSV 文件: %s', csv_path);
    end
    cleaner = onCleanup(@() fclose(fid));

    fprintf(fid, 'loop_id,axis_type,center_x_m,center_y_m,center_z_m,radius_m,current_A\n');
    N = model.params.num_loops;
    for j = 1:N
        fprintf(fid, '%d,%s,%.10f,%.10f,%.10f,%.10f,%.10f\n', ...
            j, ...
            model.params.axis_type(j), ...
            model.params.center_xyz(j, 1), ...
            model.params.center_xyz(j, 2), ...
            model.params.center_xyz(j, 3), ...
            model.params.radius_m(j), ...
            model.params.current_A(j));
    end
end
