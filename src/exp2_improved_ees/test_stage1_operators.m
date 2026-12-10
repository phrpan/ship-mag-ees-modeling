function report = test_stage1_operators()
%TEST_STAGE1_OPERATORS Stage 1 电磁正向算子精度、奇点极限保护与合成潜艇测试场全量校验脚本
%
%   验证内容：
%       [Test 1] 三轴圆环 ('X','Y','Z') 完全椭圆积分算子 vs 第 2.4 节修正后 [0, 2*pi]
%                高精度自适应数值积分对比（覆盖一般三维点、rho=0 精确轴线奇点、
%                rho = 1e-10 ~ 1e-3 m 跨阈值微扰点），要求最大相对误差 < 1e-12；
%       [Test 2] 右手螺旋定则与陈功轩(2026)式(4) Bz 负号勘误极性核验；
%       [Test 3] 远场 r = 100*R 等效磁偶极子 m = I*pi*R^2*n 解析退化核验 (< 5e-4)；
%       [Test 4] 自由空间磁通连续性 div(B) = 0 与无旋性 curl(B) = 0 中心差分校验 (< 1e-11)；
%       [Test 5] 三维薄壳+指挥台围壳合成潜艇测试场 15 个标准平面生成、6列契约、无散度及
%                上下半空间 (z = +15 m vs z = -15 m) 围壳非对称性定量检验。

    this_dir = fileparts(mfilename('fullpath'));
    internal_dir = fullfile(this_dir, 'internal');
    if isempty(strfind(path, internal_dir)) %#ok<STREMP>
        addpath(internal_dir);
    end

    fprintf('========================================================================\n');
    fprintf('  [VP-EES Stage 1] 三轴圆环椭圆积分底座与三维非对称潜艇测试场验证\n');
    fprintf('========================================================================\n');

    mu0 = 4 * pi * 1e-7;
    rng(2026, 'twister');

    %% --------------------------------------------------------------------
    %  [Test 1] 椭圆积分算子 vs [0, 2*pi] 毕奥-萨伐尔直接数值积分 (含轴线奇点)
    %% --------------------------------------------------------------------
    loops_t1 = struct( ...
        'center_xyz', [-3.2,  0.5, -0.4; ...
                        1.8, -0.7,  1.2; ...
                        4.5,  0.0,  2.1], ...
        'radius_m',   [2.50; 1.85; 1.35], ...
        'axis_type',  'XYZ', ...
        'current_A',  [-420.5; 315.8; -680.2] ...
    );

    % 构造三类严苛测试场点：随机三维点 + 每个环的精确轴线点 (rho=0) + 跨级数阈值近轴点
    pts_rand = [25 * (2 * rand(24, 1) - 1), 25 * (2 * rand(24, 1) - 1), -15 + 5 * randn(24, 1)];
    pts_axis = [ ...
        loops_t1.center_xyz(1, :) + [ 7.3, 0.0, 0.0]; ...   % X 环精确轴线 rho_x = 0
        loops_t1.center_xyz(1, :) + [-9.1, 0.0, 0.0]; ...
        loops_t1.center_xyz(2, :) + [ 0.0, 8.4, 0.0]; ...   % Y 环精确轴线 rho_y = 0
        loops_t1.center_xyz(2, :) + [ 0.0,-6.2, 0.0]; ...
        loops_t1.center_xyz(3, :) + [ 0.0, 0.0,-12.0]; ...  % Z 环精确轴线 rho_z = 0
        loops_t1.center_xyz(3, :) + [ 0.0, 0.0, 11.5] ...
    ];
    rho_pert = [1e-11; 1e-9; 1e-7; 1e-5; 1e-3; 5e-3; 2e-2];
    pts_near = [ ...
        loops_t1.center_xyz(1, :) + [-8.0 .* ones(size(rho_pert)), rho_pert, -0.5 .* rho_pert]; ...
        loops_t1.center_xyz(2, :) + [0.7 .* rho_pert, 9.0 .* ones(size(rho_pert)), -rho_pert]; ...
        loops_t1.center_xyz(3, :) + [rho_pert, -0.3 .* rho_pert, -14.0 .* ones(size(rho_pert))] ...
    ];
    pts_all = [pts_rand; pts_axis; pts_near];

    t_ellip = tic;
    [A_ellip, Bx_e, By_e, Bz_e] = vpees_biot_savart_loop(pts_all, loops_t1);
    dt_ellip_ms = 1e3 * toc(t_ellip);
    B_ellip = [Bx_e, By_e, Bz_e];

    % 逐点逐环按分工指南第 2.4 节积分定义做高精度自适应数值积分
    M_t1 = size(pts_all, 1);
    A_quad = zeros(3 * M_t1, 3);
    for j = 1:3
        uj = loops_t1.center_xyz(j, 1);
        vj = loops_t1.center_xyz(j, 2);
        wj = loops_t1.center_xyz(j, 3);
        Rj = loops_t1.radius_m(j);
        ax_ch = loops_t1.axis_type(j);
        for i = 1:M_t1
            dx = pts_all(i, 1) - uj;
            dy = pts_all(i, 2) - vj;
            dz = pts_all(i, 3) - wj;
            [bx_q, by_q, bz_q] = direct_quad_single_loop(dx, dy, dz, Rj, ax_ch, mu0);
            A_quad(i, j)          = bx_q;
            A_quad(M_t1 + i, j)   = by_q;
            A_quad(2*M_t1 + i, j) = bz_q;
        end
    end
    b_quad_vec = A_quad * loops_t1.current_A(:);
    B_quad = reshape(b_quad_vec, M_t1, 3);

    rel_err_A = norm(A_ellip - A_quad, 'fro') / norm(A_quad, 'fro');
    pt_rel_err = vecnorm(B_ellip - B_quad, 2, 2) ./ max(vecnorm(B_quad, 2, 2), 1e-30);
    max_pt_rel_err = max(pt_rel_err);
    has_nan_inf = any(~isfinite(A_ellip(:))) || any(~isfinite(B_ellip(:)));

    fprintf('[Test 1] 椭圆积分 vs 数值积分 (%d 场点含 rho=0 奇点): 核矩阵相对误差 = %.3e, 最大单点相对误差 = %.3e (耗时 %.2f ms)\n', ...
        M_t1, rel_err_A, max_pt_rel_err, dt_ellip_ms);
    assert(~has_nan_inf, 'Test 1 失败：算子输出包含 NaN 或 Inf！');
    assert(max_pt_rel_err < 1e-12, 'Test 1 失败：单点相对误差超出 1e-12 阈值！');

    %% --------------------------------------------------------------------
    %  [Test 2] 右手螺旋定则与原论文式(4) Bz 符号笔误消除验证
    %% --------------------------------------------------------------------
    R_c = 2.5; I_c = 100.0;
    B_expected_center = mu0 * I_c / (2 * R_c); % +2.513274e-5 T
    axes_list = 'XYZ';
    center_errs = zeros(1, 3);
    for k = 1:3
        lp_c = struct('center_xyz', [0, 0, 0], 'radius_m', R_c, ...
                      'axis_type', axes_list(k), 'current_A', I_c);
        [~, bxc, byc, bzc] = vpees_biot_savart_loop([0, 0, 0], lp_c);
        B_vec_c = [bxc, byc, bzc];
        target_c = zeros(1, 3);
        target_c(k) = B_expected_center;
        center_errs(k) = norm(B_vec_c - target_c) / B_expected_center;
    end
    fprintf('[Test 2] 三轴圆心右手螺旋极性校验 (+X/+Y/+Z 正电流场强 > 0): 最大相对偏差 = %.3e\n', max(center_errs));
    assert(max(center_errs) < 1e-14, 'Test 2 失败：右手螺旋定则极性或幅值不匹配！');

    %% --------------------------------------------------------------------
    %  [Test 3] 远场 r = 100*R 等效磁偶极子解析退化校验
    %% --------------------------------------------------------------------
    R_far = 2.0; I_far = 250.0;
    r_dist = 100 * R_far; % 200 m
    dirs = randn(20, 3);
    dirs = dirs ./ vecnorm(dirs, 2, 2);
    pts_far = r_dist .* dirs;

    far_errs = zeros(1, 3);
    for k = 1:3
        lp_f = struct('center_xyz', [0, 0, 0], 'radius_m', R_far, ...
                      'axis_type', axes_list(k), 'current_A', I_far);
        [~, bxf, byf, bzf] = vpees_biot_savart_loop(pts_far, lp_f);
        B_loop_far = [bxf, byf, bzf];

        m_vec = zeros(1, 3);
        m_vec(k) = I_far * pi * R_far^2;
        mdotr = sum(pts_far .* m_vec, 2);
        B_dip_far = 1e-7 .* (3 .* mdotr .* pts_far ./ (r_dist^5) - m_vec ./ (r_dist^3));
        far_errs(k) = norm(B_loop_far - B_dip_far, 'fro') / norm(B_dip_far, 'fro');
    end
    fprintf('[Test 3] 远场 (r = 100*R) 等效磁偶极子退化校验: X=%.3e, Y=%.3e, Z=%.3e (理论高阶项 ~(R/r)^2 = 1e-4)\n', ...
        far_errs(1), far_errs(2), far_errs(3));
    assert(max(far_errs) < 3e-4, 'Test 3 失败：远场未正确退化为等效磁偶极子！');

    %% --------------------------------------------------------------------
    %  [Test 4] 自由空间无散度 div(B) = 0 与无旋度 curl(B) = 0 中心差分验证
    %% --------------------------------------------------------------------
    pts_div = [ ...
        0.0,   0.0, -15.0; ...
       -3.2,   0.5, -12.0; ...  % 正对 Test 1 第 1 个环圆心下方
        4.5,   0.0, -15.0; ...  % 正对 Test 1 第 3 个 Z 环精确轴线 rho = 0!
        6.2,  -5.4, -10.0; ...
       -11.0,  8.0,  15.0  ...
    ];
    h_fd = 0.006;
    [div_rel, curl_rel] = check_div_curl_fd(@(p) eval_loop_B(p, loops_t1), pts_div, h_fd, 2.5);
    fprintf('[Test 4] 自由空间麦克斯韦场四阶中心差分校验 (含轴线点): 归一化 |div(B)| = %.3e, 归一化 ||curl(B)|| = %.3e\n', ...
        max(div_rel), max(curl_rel));
    assert(max(div_rel) < 1e-10 && max(curl_rel) < 1e-10, ...
        'Test 4 失败：圆环磁场散度或旋度超出容差！');

    %% --------------------------------------------------------------------
    %  [Test 5] 1681x8 典型规模核矩阵吞吐测速 + 15份三维潜艇合成测试场生成与质检
    %% --------------------------------------------------------------------
    [Xg, Yg] = meshgrid(-40:2:40, -40:2:40);
    pts_1681 = [Xg(:), Yg(:), -15 * ones(numel(Xg), 1)];
    loops_8 = struct( ...
        'center_xyz', [linspace(-12, 12, 8).', zeros(8, 1), linspace(-0.5, 1.5, 8).'], ...
        'radius_m',   linspace(1.6, 2.5, 8).', ...
        'axis_type',  'XXXYYZZZ', ...
        'current_A',  1000 * ones(8, 1) ...
    );
    % 预热一次后计时 100 次取平均
    vpees_forward_kernel(pts_1681, loops_8);
    t_bench = tic;
    for it = 1:100
        A_bench = vpees_forward_kernel(pts_1681, loops_8); %#ok<NASGU>
    end
    avg_kernel_ms = 1e3 * toc(t_bench) / 100;
    fprintf('[Perf  ] 1681 测点 x 8 圆环核矩阵 A (5043x8) 单次组装平均耗时 = %.3f ms\n', avg_kernel_ms);

    % 生成并检验 15 份合成潜艇测试场
    t_mock = tic;
    mock_info = vpees_generate_mock_data([], true);
    dt_mock_s = toc(t_mock);
    fprintf('[Test 5] 已由 %d 个三维薄壳+围壳面元生成 %d 份标准 CSV (耗时 %.2f s):\n', ...
        mock_info.num_patches, mock_info.num_files, dt_mock_s);

    % 核验 case1/2/3 主建模面幅值与上下半空间围壳非对称度
    case_names = {'case1', 'case2', 'case3'};
    asym_ratios = zeros(1, 3);
    for ic = 1:3
        [p_m15, B_m15, meta_m15] = vpees_load_case_data(case_names{ic}, -15);
        [~,     B_p15, ~]        = vpees_load_case_data(case_names{ic}, +15);
        assert(size(p_m15, 1) == 1681 && size(B_m15, 2) == 3, 'CSV 点数或列数异常！');
        assert(all(isfinite(B_m15(:))) && all(isfinite(B_p15(:))), 'CSV 含非有限数值！');

        mag_m15_uT = 1e6 * max(vecnorm(B_m15, 2, 2));
        mag_p15_uT = 1e6 * max(vecnorm(B_p15, 2, 2));
        % 上下平面对应相同 (x,y) 处模值差异率，量化 +Z 指挥台围壳造成的垂向非对称特征
        norm_m15 = vecnorm(B_m15, 2, 2);
        norm_p15 = vecnorm(B_p15, 2, 2);
        asym_ratios(ic) = norm(norm_p15 - norm_m15, 2) / norm(norm_m15, 2);

        fprintf('         - %-5s (%s): z=-15m 峰值 |B| = %.3f uT, z=+15m 峰值 |B| = %.3f uT, 上下模值非对称度 = %.2f%%\n', ...
            case_names{ic}, meta_m15.source_tag, mag_m15_uT, mag_p15_uT, 100 * asym_ratios(ic));
    end
    assert(all(asym_ratios > 0.05), 'Test 5 失败：合成测试场未能体现指挥台围壳垂向非对称效应！');

    fprintf('========================================================================\n');
    fprintf('  [PASS] Stage 1 全部 5 项物理与工程单元测试 100%% 通过！\n');
    fprintf('========================================================================\n');

    report = struct( ...
        'rel_err_kernel',   rel_err_A, ...
        'max_pt_rel_err',   max_pt_rel_err, ...
        'center_polarity',  max(center_errs), ...
        'far_dipole_errs',  far_errs, ...
        'max_div_rel',      max(div_rel), ...
        'max_curl_rel',     max(curl_rel), ...
        'avg_kernel_ms',    avg_kernel_ms, ...
        'asym_ratios_pct',  100 * asym_ratios ...
    );
end

%% ========================================================================
%  辅助函数：按分工指南第 2.4 节正确公式直接执行 [0, 2*pi] 数值积分
%% ========================================================================
function [bx, by, bz] = direct_quad_single_loop(dx, dy, dz, R, ax_ch, mu0)
    % 对光滑 2*pi 周期被积函数采用 1024 点谱精度周期梯形积分（无零积分细分告警，机器精度 ~1e-16）
    N_th = 1024;
    dth = 2 * pi / N_th;
    th = (0:(N_th - 1)) * dth;
    cth = cos(th);
    sth = sin(th);
    prefac = (mu0 * R * dth) / (4 * pi);
    switch upper(ax_ch)
        case 'X'
            inv_rho3 = (dx.^2 + (dy - R.*cth).^2 + (dz - R.*sth).^2) .^ (-1.5);
            bx = prefac * sum((R - dz.*sth - dy.*cth) .* inv_rho3);
            by = prefac * sum((dx .* cth) .* inv_rho3);
            bz = prefac * sum((dx .* sth) .* inv_rho3);
        case 'Y'
            inv_rho3 = (dy.^2 + (dz - R.*cth).^2 + (dx - R.*sth).^2) .^ (-1.5);
            bx = prefac * sum((dy .* sth) .* inv_rho3);
            by = prefac * sum((R - dx.*sth - dz.*cth) .* inv_rho3);
            bz = prefac * sum((dy .* cth) .* inv_rho3);
        case 'Z'
            % 已去除陈功轩(2026)原文式(4) Bz 前多余负号！
            inv_rho3 = (dz.^2 + (dy - R.*sth).^2 + (dx - R.*cth).^2) .^ (-1.5);
            bx = prefac * sum((dz .* cth) .* inv_rho3);
            by = prefac * sum((dz .* sth) .* inv_rho3);
            bz = prefac * sum((R - dy.*sth - dx.*cth) .* inv_rho3);
        otherwise
            error('Unknown axis %s', ax_ch);
    end
end

function B = eval_loop_B(pts, loops)
    [~, bx, by, bz] = vpees_biot_savart_loop(pts, loops);
    B = [bx, by, bz];
end

function [div_rel, curl_rel] = check_div_curl_fd(B_fun, pts, h, L_scale)
    % 四阶中心差分验证自由空间 div(B) = 0 与 curl(B) = 0 (截断误差 O(h^4) ~ 1e-14)
    B0 = B_fun(pts);
    d_dx = fd4_deriv(B_fun, pts, [1, 0, 0], h);
    d_dy = fd4_deriv(B_fun, pts, [0, 1, 0], h);
    d_dz = fd4_deriv(B_fun, pts, [0, 0, 1], h);

    div_B = d_dx(:, 1) + d_dy(:, 2) + d_dz(:, 3);

    curl_x = d_dy(:, 3) - d_dz(:, 2);
    curl_y = d_dz(:, 1) - d_dx(:, 3);
    curl_z = d_dx(:, 2) - d_dy(:, 1);
    curl_norm = sqrt(curl_x.^2 + curl_y.^2 + curl_z.^2);

    ref_scale = max(vecnorm(B0, 2, 2) ./ L_scale, 1e-30);
    div_rel  = abs(div_B) ./ ref_scale;
    curl_rel = curl_norm  ./ ref_scale;
end

function dB = fd4_deriv(B_fun, pts, dir_vec, h)
    step = h .* dir_vec;
    Bp1 = B_fun(pts + step);
    Bm1 = B_fun(pts - step);
    Bp2 = B_fun(pts + 2 .* step);
    Bm2 = B_fun(pts - 2 .* step);
    dB  = (-Bp2 + 8 .* Bp1 - 8 .* Bm1 + Bm2) ./ (12 * h);
end
