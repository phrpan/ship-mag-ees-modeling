function restore = member2_internal_path()
% 仅在调用期间加入同仓库的依赖目录。
folder = fullfile(fileparts(fileparts(mfilename('fullpath'))),'exp2_improved_ees','internal');
restore = [];
if ~contains([pathsep path pathsep],[pathsep folder pathsep])
    addpath(folder);
    restore = onCleanup(@() rmpath(folder));
end
end
