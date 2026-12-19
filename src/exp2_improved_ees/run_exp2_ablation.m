function ablation_summary = run_exp2_ablation(make_plots)
%RUN_EXP2_ABLATION 改进型电性等效源 (VP-EES) 四级递进消融实验与全工况模型导出主脚本
%
%   ablation_summary = run_exp2_ablation(make_plots)
%
%   功能描述（Stage 3 核心主入口）：
%       在固定随机种子 rng(2026) 与严格控制变量矩阵下，对三种标准地磁工况 (case1, case2, case3)
%       依次运行四级递进消融模型：
%         - M0: 原论文定半径 (R=2.5m) + 1m整数网格 + 内层随机 EFWA 搜电流基准；
%         - M1: 定半径 (R=2.5m) + 1m整数网格 + 变投影 (VP) 闭式自适应岭阻尼解析电流消元；
%         - M2: VP + 连续轴向坐标 + 贴合潜艇首尾锥度流线变半径包络 R_hull(x) + 条件数软约束；
%         - M3: 完整版 VP-EES (VP + 连续位置 + 变半径包络 + 指挥台围壳垂向偏置 w_j + 条件数软约束)。
%
%   交付输出产物：
%       1. 标准预训练模型包：results/models/model_improved_vpees_case{1,2,3}.mat
%       2. 等效物理线圈参数表：results/models/coils_improved_vpees_case{1,2,3}.csv
%       3. 四级消融定量汇总表：results/tables/ablation_vpees.csv & ablation_vpees.md
%       4. 出版级双格式高清对比图：results/figures/exp2_improved/fig{1..4}_*.{pdf,png}

    if nargin < 1 || isempty(make_plots)
        make_plots = true;
    end

    this_dir = fileparts(mfilename('fullpath'));
    internal_dir = fullfile(this_dir, 'internal');
    if isempty(strfind(path, internal_dir)) %#ok<STREMP>
        addpath(internal_dir);
    end
    if isempty(strfind(path, this_dir)) %#ok<STREMP>
        addpath(this_dir);
    end

    repo_root  = fileparts(fileparts(this_dir));
    models_dir = fullfile(repo_root, 'results', 'models');
    tables_dir = fullfile(repo_root, 'results', 'tables');
    figs_dir   = fullfile(repo_root, 'results', 'figures', 'exp2_improved');

    if ~isfolder(models_dir), mkdir(models_dir); end
    if ~isfolder(tables_dir), mkdir(tables_dir); end
    if ~isfolder(figs_dir),   mkdir(figs_dir);   end

    fprintf('=========================================================================================\n');
    fprintf('  [VP-EES Stage 3] 四级递进消融实验 (M0 -> M1 -> M2 -> M3) 全工况运行启动\n');
    fprintf('=========================================================================================\n');

    rng(2026, 'twister');

    % 三组标准地磁工况与严格锁定的圆环朝向拓扑
    case_specs = struct( ...
        'case_id',    {'case1',   'case2',     'case3'}, ...
        'desc_cn',    {'极地垂直场', '低纬斜交场', '三轴全分量斜交场'}, ...
        'fixed_axes', {'XZZZZ',   'XXXXZZZ',   'XXXYYZZZ'} ...
    );
    levels = {'M0', 'M1', 'M2', 'M3'};
    level_names = { ...
        'M0_Baseline_EFWA', ...
        'M1_VP_Accel_Only', ...
        'M2_VP_Cont_VarRadius', ...
        'M3_Full_VPEES_SailOffset' ...
    };
    z_list = [-15, -10, -20, -30, +15];

    num_cases  = numel(case_specs);
    num_levels = numel(levels);
    all_models = cell(num_cases, num_levels);
    case_planes = cell(num_cases, 1);

    % 统一外层同源增强烟花算法 (CEFWA) 超参数预算（确保四级消融绝对公平）
    base_opts = struct( ...
        'rng_seed',   2026, ...
        'N_fw',       14, ...
        'M_sp',       36, ...
        'N_gauss',    6, ...
        'G_max',      65, ...
        'lambda0',    1e-8, ...
        'kappa_th',   50.0, ...
        'output_dir', models_dir, ...
        'verbose',    false ...
    );

    rows_cell = cell(num_cases * num_levels, 14);
    row_ptr = 0;

    for ic = 1:num_cases
        cid  = case_specs(ic).case_id;
        axes_lock = case_specs(ic).fixed_axes;

        % 加载本工况全部 5 个平面数据
        planes = struct();
        for iz = 1:numel(z_list)
            zv = z_list(iz);
            [p_z, B_z, meta_z] = vpees_load_case_data(cid, zv);
            planes(iz).z_m     = zv;
            planes(iz).pts_xyz = p_z;
            planes(iz).B_true  = B_z;
            planes(iz).source  = meta_z.source_tag;
        end
        case_planes{ic} = planes;

        pts_train = planes(1).pts_xyz; % z = -15 m
        B_train   = planes(1).B_true;

        fprintf('\n>>> 工况 %s (%s | 锁定拓扑: %s, N=%d | 数据源: %s)\n', ...
            cid, case_specs(ic).desc_cn, axes_lock, numel(axes_lock), planes(1).source);
        fprintf('-----------------------------------------------------------------------------------------\n');
        fprintf('  层级 |  耗时(s) | 加速比  | Cond(A) |  适应度F  | z=-15(训) | z=-10(近) | z=-20(远) | z=-30(深) | z=+15(上空)\n');
        fprintf('-----------------------------------------------------------------------------------------\n');

        t_m0 = NaN;
        for il = 1:num_levels
            lvl = levels{il};
            opts_run = base_opts;
            opts_run.case_id        = cid;
            opts_run.fixed_axes     = axes_lock;
            opts_run.ablation_level = lvl;
            % 仅对完整版 M3 导出标准模型文件与线圈物理参数表
            opts_run.export_model   = strcmp(lvl, 'M3');

            md = train_improved_vpees(pts_train, B_train, opts_run);
            all_models{ic, il} = md;

            if il == 1
                t_m0 = md.runtime_sec;
            end
            speedup = t_m0 / max(md.runtime_sec, 1e-6);

            % 在 5 个标准高度平面评估相对误差 RE (%)
            re_planes = zeros(1, numel(z_list));
            for iz = 1:numel(z_list)
                B_pred_z = predict_improved_vpees(md, planes(iz).pts_xyz);
                met_z    = vpees_calc_metrics(B_pred_z, planes(iz).B_true);
                re_planes(iz) = met_z.rel_error_pct;
            end

            max_curr = max(abs(md.params.current_A));

            fprintf('  %-4s | %8.3f | %6.1fx | %7.2f | %9.1f | %8.2f%% | %8.2f%% | %8.2f%% | %8.2f%% | %9.2f%%\n', ...
                lvl, md.runtime_sec, speedup, md.cond_num, md.fitness_F, ...
                re_planes(1), re_planes(2), re_planes(3), re_planes(4), re_planes(5));

            row_ptr = row_ptr + 1;
            rows_cell(row_ptr, :) = { ...
                cid, ...
                lvl, ...
                level_names{il}, ...
                md.params.num_loops, ...
                md.params.axis_type, ...
                md.runtime_sec, ...
                speedup, ...
                md.cond_num, ...
                md.fitness_F, ...
                re_planes(1), ...
                re_planes(2), ...
                re_planes(3), ...
                re_planes(4), ...
                max_curr ...
            };
            % 追加第 15 列 z=+15m 外推误差（保持清晰列序）
            rows_ext{row_ptr, 1} = re_planes(5); %#ok<AGROW>
        end
        fprintf('-----------------------------------------------------------------------------------------\n');
    end

    % 组装标准 Table 并写出 results/tables/ablation_vpees.csv 与 .md
    col_names = { ...
        'case_id', 'ablation_level', 'model_desc', 'num_loops', 'axis_topology', ...
        'runtime_sec', 'speedup_vs_M0', 'cond_num', 'fitness_F', ...
        'train_RE_z_minus15_pct', 'extrap_RE_z_minus10_pct', ...
        'extrap_RE_z_minus20_pct', 'extrap_RE_z_minus30_pct', ...
        'extrap_RE_z_plus15_pct', 'max_abs_current_A' ...
    };
    full_cells = [rows_cell(:, 1:13), rows_ext, rows_cell(:, 14)];
    T_ablation = cell2table(full_cells, 'VariableNames', col_names);

    csv_table_path = fullfile(tables_dir, 'ablation_vpees.csv');
    writetable(T_ablation, csv_table_path);

    md_table_path = fullfile(tables_dir, 'ablation_vpees.md');
    write_markdown_three_line_table(md_table_path, T_ablation);

    fprintf('\n[Table] 四级消融定量三线表已导出：\n');
    fprintf('        - CSV: %s\n', csv_table_path);
    fprintf('        - MD : %s\n', md_table_path);

    ablation_summary = struct( ...
        'table',          T_ablation, ...
        'models',         {all_models}, ...
        'case_specs',     case_specs, ...
        'case_planes',    {case_planes}, ...
        'csv_table_path', csv_table_path, ...
        'md_table_path',  md_table_path, ...
        'figs_dir',       figs_dir ...
    );

    if make_plots
        fig_paths = plot_exp2_ablation_figures(ablation_summary, figs_dir);
        ablation_summary.fig_paths = fig_paths;
    end
end

%% ========================================================================
%  辅助函数：生成可直接粘贴进论文第 4.1 节的 Markdown 学术三线表
%% ========================================================================
function write_markdown_three_line_table(md_path, T)
    fid = fopen(md_path, 'w');
    if fid < 0
        error('run_exp2_ablation:FileWriteError', '无法写入 Markdown 表格: %s', md_path);
    end
    cleaner = onCleanup(@() fclose(fid));

    fprintf(fid, '# 改进型电性等效源 (VP-EES) 四级递进消融实验定量对比总表\n\n');
    fprintf(fid, '| 工况 | 消融层级 | 拓扑 ($N$) | 耗时 (s) | 加速比 | 条件数 $\\kappa_2(A)$ | 适应度 $F$ | $z=-15\\text{ m}$ (训练) | $z=-10\\text{ m}$ (近场) | $z=-20\\text{ m}$ (远场) | $z=-30\\text{ m}$ (深场) | $z=+15\\text{ m}$ (上空) |\n');
    fprintf(fid, '| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |\n');

    for r = 1:height(T)
        fprintf(fid, '| `%s` | **%s** | `%s` (%d) | %.3f | %.1fx | %.2f | %.1f | %.2f%% | %.2f%% | %.2f%% | %.2f%% | %.2f%% |\n', ...
            T.case_id{r}, ...
            T.ablation_level{r}, ...
            T.axis_topology{r}, ...
            T.num_loops(r), ...
            T.runtime_sec(r), ...
            T.speedup_vs_M0(r), ...
            T.cond_num(r), ...
            T.fitness_F(r), ...
            T.train_RE_z_minus15_pct(r), ...
            T.extrap_RE_z_minus10_pct(r), ...
            T.extrap_RE_z_minus20_pct(r), ...
            T.extrap_RE_z_minus30_pct(r), ...
            T.extrap_RE_z_plus15_pct(r));
    end
end
