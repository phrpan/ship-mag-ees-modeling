function info = generate_mock_data(output_dir,force_regen)
% 复用组内合成场，默认输出到临时目录，避免与正式输入混用。
if nargin < 1 || isempty(output_dir)
    output_dir = fullfile(tempdir,'ees_member2_mock');
end
if nargin < 2
    force_regen = false;
end
restore = member2_internal_path(); %#ok<NASGU>
info = vpees_generate_mock_data(output_dir,force_regen);
end
