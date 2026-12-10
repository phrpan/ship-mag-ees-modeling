function [A, Bx, By, Bz] = vpees_forward_kernel(pts_xyz, loops, currents)
%VPEES_FORWARD_KERNEL 公共圆环正向算子无缝适配器（优先调用 src/common/biot_savart_loop.m）
%
%   功能描述：
%       自动检测仓库 `src/common/biot_savart_loop.m`（组员 2 交付）是否已就位：
%       - 若已就位，优先调用公共 `biot_savart_loop` 并自动对齐核矩阵 A 行排布为 [Ax; Ay; Az]；
%       - 若尚未推送，零等待回退调用本模块内置高速算子 `vpees_biot_savart_loop`。

    persistent checked_common has_common common_interleaved

    if isempty(checked_common)
        this_dir = fileparts(mfilename('fullpath'));
        common_dir = fullfile(fileparts(fileparts(this_dir)), 'common');
        common_file = fullfile(common_dir, 'biot_savart_loop.m');
        if isfile(common_file)
            if isempty(strfind(path, common_dir)) %#ok<STREMP>
                addpath(common_dir);
            end
            % 用 2 个测试点探测组员 2 核矩阵 A 是分块排布 [Ax;Ay;Az] 还是交错排布 [Ax1;Ay1;Az1;...]
            try
                test_pts = [1.5, -2.0, -15.0; -3.0, 4.0, -15.0];
                test_loop = struct('center_xyz', [0, 0, 0], 'radius_m', 2.5, ...
                                   'axis_type', 'Z', 'current_A', 1.0);
                [A_test, bx_t, ~, ~] = biot_savart_loop(test_pts, test_loop, 1.0);
                err_block = norm(A_test(1:2, 1) - bx_t(:));
                err_inter = norm(A_test(1:3:6, 1) - bx_t(:));
                has_common = true;
                common_interleaved = (err_inter < err_block);
            catch
                has_common = false;
                common_interleaved = false;
            end
        else
            has_common = false;
            common_interleaved = false;
        end
        checked_common = true;
    end

    if has_common
        if nargin < 3
            currents = [];
        end
        if nargout > 1
            [A_raw, Bx, By, Bz] = biot_savart_loop(pts_xyz, loops, currents);
        else
            A_raw = biot_savart_loop(pts_xyz, loops, currents);
        end
        if common_interleaved
            A = [A_raw(1:3:end, :); A_raw(2:3:end, :); A_raw(3:3:end, :)];
        else
            A = A_raw;
        end
    else
        if nargin < 3
            currents = [];
        end
        if nargout > 1
            [A, Bx, By, Bz] = vpees_biot_savart_loop(pts_xyz, loops, currents);
        else
            A = vpees_biot_savart_loop(pts_xyz, loops, currents);
        end
    end
end
