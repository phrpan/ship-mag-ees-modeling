function [pts_xyz, B_true, meta] = vpees_load_case_data(case_id, z_val)
%VPEES_LOAD_CASE_DATA 标准潜艇磁场数据加载适配器（优先读取 data/ COMSOL 代理场，无缝回退合成场）
%
%   [pts_xyz, B_true, meta] = vpees_load_case_data(case_id, z_val)
%
%   数据读取逻辑：
%       1. 优先读取仓库根目录 `data/sub_<case>_z<depth>.csv` 标准三维有限元正演扰动场数据；
%       2. 若目标数据文件不存在，按需自动生成 `src/exp2_improved_ees/mock_data/` 下的
%          三维薄壳+围壳合成测试场供独立单元测试使用。

    if nargin < 1 || isempty(case_id)
        case_id = 'case1';
    end
    if nargin < 2 || isempty(z_val)
        z_val = -15;
    end

    if z_val > 0
        fname = sprintf('sub_%s_z+%d.csv', char(case_id), round(z_val));
    else
        fname = sprintf('sub_%s_z%d.csv', char(case_id), round(z_val));
    end

    this_dir   = fileparts(mfilename('fullpath'));
    module_dir = fileparts(this_dir);
    repo_root  = fileparts(fileparts(module_dir));

    comsol_csv = fullfile(repo_root, 'data', fname);
    mock_dir   = fullfile(module_dir, 'mock_data');
    mock_csv   = fullfile(mock_dir, fname);

    if isfile(comsol_csv)
        target_csv = comsol_csv;
        source_tag = 'comsol_proxy_simulation';
    else
        if ~isfile(mock_csv)
            vpees_generate_mock_data(mock_dir, false);
        end
        target_csv = mock_csv;
        source_tag = 'synthetic_3d_shell_mock';
    end

    T = readtable(target_csv);
    req_cols = {'x_m', 'y_m', 'z_m', 'Bx_T', 'By_T', 'Bz_T'};
    if ~all(ismember(req_cols, T.Properties.VariableNames))
        error('vpees_load_case_data:InvalidCSVHeader', ...
            '数据文件 %s 表头不符合第 2.2 节 6 列标准契约。', target_csv);
    end

    pts_xyz = [double(T.x_m), double(T.y_m), double(T.z_m)];
    B_true  = [double(T.Bx_T), double(T.By_T), double(T.Bz_T)];

    meta = struct( ...
        'case_id',    char(case_id), ...
        'z_m',        double(z_val), ...
        'file_path',  target_csv, ...
        'source_tag', source_tag, ...
        'num_points', size(pts_xyz, 1) ...
    );
end
