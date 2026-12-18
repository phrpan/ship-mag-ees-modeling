function report = main_run_all(opts)
%MAIN_RUN_ALL 舰艇电性等效源与磁性混合源全流程一键复现总控脚本
%
%   report = main_run_all()
%   report = main_run_all(struct('run_ablation', true, 'run_cross_eval', true))
%
%   功能说明：
%       按模块化契约依次执行全仓库纯 MATLAB 建模、消融与横向评测流水线（固定随机种子 rng(2026)）：
%         1. 公共圆环完全椭圆积分算子单元测试 (src/common/test_common_operators.m)
%         2. 陈功轩(2026)增强型烟花算法(EFWA)基准建模复现 (src/exp1_baseline_ees/run_exp1_baseline.m)
%         3. 改进型变投影电性等效源(VP-EES)四级消融实验 (src/exp2_improved_ees/run_exp2_ablation.m)
%         4. 磁偶极子阵列+旋转椭球混合模型病态剖析与求解 (src/exp3_magnetic_dipole/run_exp3_magnetic.m)
%         5. 五大模型三大工程工况（抗噪/跨深度外推/三航迹稀疏）横向评测 (src/exp4_cross_eval/run_cross_evaluation.m)
%         6. 若存在 COMSOL 回代场文件 (results/backcheck/fields/*.csv)，自动执行回代误差与磁场对比出图
%
%   物理铁律：
%       全域强制 SI 国际单位制 (m, A, T, A*m^2)，输入场均为扣除背景地磁场后的潜艇约化扰动场。

    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    run_exp1   = get_flag(opts, 'run_exp1', true);
    run_exp2   = get_flag(opts, 'run_exp2', true);
    run_exp3   = get_flag(opts, 'run_exp3', true);
    run_exp4   = get_flag(opts, 'run_exp4', true);
    make_plots = get_flag(opts, 'make_plots', true);

    repo_root = fileparts(mfilename('fullpath'));
    orig_path = path;
    cleanup_guard = onCleanup(@() path(orig_path));

    addpath( ...
        fullfile(repo_root, 'src', 'common'), ...
        fullfile(repo_root, 'src', 'exp1_baseline_ees'), ...
        fullfile(repo_root, 'src', 'exp2_improved_ees'), ...
        fullfile(repo_root, 'src', 'exp3_magnetic_dipole'), ...
        fullfile(repo_root, 'src', 'exp4_cross_eval'), ...
        fullfile(repo_root, 'comsol', 'backcheck_coils') ...
    );

    rng(2026, 'twister');
    t_all = tic;
    report = struct();

    fprintf('=========================================================================\n');
    fprintf('  [ship-mag-ees-modeling] 全流程一键复现流水线启动 (SI 单位制, rng=2026)\n');
    fprintf('=========================================================================\n');

    % 1. 公共完全椭圆积分圆环算子物理校核
    fprintf('\n[1/5] 校验三轴载流圆环完全椭圆积分公共算子...\n');
    test_common_operators();
    test_stage1_operators();

    % 2. 实验 1：EFWA 基准电性等效源建模
    if run_exp1
        fprintf('\n[2/5] 运行实验 1：陈功轩(2026) EFWA 基准电性等效源建模...\n');
        models_dir = fullfile(repo_root, 'results', 'models');
        figs_exp1  = fullfile(repo_root, 'results', 'figures', 'exp1_baseline');
        delete_matching(models_dir, {'model_baseline_ees_*.mat', 'coils_baseline_ees_*.csv'});
        delete_matching(figs_exp1,  {'*.png', '*.pdf', 'history_*.csv'});
        report.exp1 = run_exp1_baseline('formal', struct('generations', 8, 'iterations', 90));
    end

    % 3. 实验 2：改进型 VP-EES 四级消融实验
    if run_exp2
        fprintf('\n[3/5] 运行实验 2：改进型电性等效源 (VP-EES) 四级消融实验...\n');
        report.exp2 = run_exp2_ablation(make_plots);
    end

    % 4. 实验 3：磁偶极子+旋转椭球混合模型与病态奇异值剖析
    if run_exp3
        fprintf('\n[4/5] 运行实验 3：磁偶极子+椭球混合模型病态分析与三求解器对比...\n');
        test_magnetic_hybrid();
        report.exp3 = run_exp3_magnetic('comsol');
    end

    % 5. 实验 4：五大模型多维工程工况横向评测与线圈回代对比
    if run_exp4
        fprintf('\n[5/5] 运行实验 4：抗噪、跨深度/高空双向外推与消磁站稀疏航迹横向评测...\n');
        report.exp4 = run_cross_evaluation(Mode="team", Plots=make_plots);
    end

    backcheck_dir = fullfile(repo_root, 'results', 'backcheck', 'fields');
    coil_csv = fullfile(repo_root, 'results', 'models', 'coils_improved_vpees_case1.csv');
    if isfolder(backcheck_dir) && isfile(fullfile(backcheck_dir, 'coil_improved_vpees_case1_z-15.csv')) && isfile(coil_csv)
        fprintf('\n[附加] 检测到 COMSOL 线圈回代场数据，自动执行回代误差核验与出图...\n');
        report.backcheck = compare_coil_backcheck( ...
            CoilFile=coil_csv, ...
            CaseId="case1", ...
            MethodTag="improved_vpees", ...
            CoilFieldDir=backcheck_dir, ...
            TruthDir=fullfile(repo_root, 'data'), ...
            OutputDir=fullfile(repo_root, 'results', 'backcheck') ...
        );
    end

    report.total_runtime_sec = toc(t_all);
    fprintf('\n=========================================================================\n');
    fprintf('  [DONE] 全流程运行完毕！总耗时: %.1f s\n', report.total_runtime_sec);
    fprintf('=========================================================================\n');
end

function flag = get_flag(s, name, def_val)
    if isfield(s, name) && ~isempty(s.(name))
        flag = logical(s.(name));
    else
        flag = def_val;
    end
end

function delete_matching(folder_path, patterns)
    if ~isfolder(folder_path)
        return;
    end
    for i = 1:numel(patterns)
        files = dir(fullfile(folder_path, patterns{i}));
        for j = 1:numel(files)
            delete(fullfile(folder_path, files(j).name));
        end
    end
end
