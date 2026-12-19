function info = generate_mock_data(output_dir,force_regen)
% 生成用于单元测试的三维合成扰动磁场数据，默认输出至系统临时目录。
if nargin < 1 || isempty(output_dir)
    output_dir = fullfile(tempdir,'ees_synthetic_mock');
end
if nargin < 2
    force_regen = false;
end
restore = common_internal_path(); %#ok<NASGU>
info = vpees_generate_mock_data(output_dir,force_regen);
end
