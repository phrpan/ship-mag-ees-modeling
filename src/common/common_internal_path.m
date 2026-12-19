function restore = common_internal_path()
%COMMON_INTERNAL_PATH 仅在调用期间动态挂载底层完全椭圆积分算子路径。
folder = fullfile(fileparts(fileparts(mfilename('fullpath'))),'exp2_improved_ees','internal');
restore = [];
if ~contains([pathsep path pathsep],[pathsep folder pathsep])
    addpath(folder);
    restore = onCleanup(@() rmpath(folder));
end
end
