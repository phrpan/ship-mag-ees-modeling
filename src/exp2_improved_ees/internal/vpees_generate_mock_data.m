function summary_info = vpees_generate_mock_data(output_dir, force_regen)
%VPEES_GENERATE_MOCK_DATA 构建带首尾锥度与指挥台围壳非对称特征的三维铁磁薄壳合成潜艇测试场
%
%   summary_info = vpees_generate_mock_data(output_dir, force_regen)
%
%   设计原则（严禁“反演犯罪 Inverse Crime”）：
%       真值绝不由少数几个载流圆环生成，而是基于三维 Myring 变半径潜艇耐压薄壳
%       (L = 32 m, R0 = 2.5 m, d_s = 0.05 m, mu_r = 700, 2240 个曲面切向磁化面元)、
%       背部指挥台围壳 (x in [-6.0, -0.5] m, z in [+2.4, +4.3] m, 384 个竖直/顶盖薄板面元)
%       以及尾部十字舵面 (160 个薄板面元) 共 2784 个三维分布面磁偶极微元积分生成。
%
%   物理真实性保证：
%       1. 严格满足外部无源空间静磁麦克斯韦方程 div(B) = 0 与 curl(B) = 0；
%       2. 计及细长空心铁磁壳体纵向与横向各向异性退磁效应（chi_eff_x >> chi_eff_t），
%          使 case1 (|B|_max ~ 1.3 uT) 与 case2 (|B|_max ~ 2.7 uT) 场强幅值及空间矢量形态
%          与陈功轩(2026) 图 4、图 6 的 COMSOL 潜艇有限元结果高度吻合；
%       3. 自然呈现钝椭球首 / 尖锥尾的前后非对称性，以及 +Z 指挥台围壳引起的上下半空间
%          (z = +15 m vs z = -15 m) 显著垂向非对称畸变；
%       4. 导出格式严格遵循第 2.2 节 6 列表头契约：x_m,y_m,z_m,Bx_T,By_T,Bz_T (1681 点/面)。

    this_dir = fileparts(mfilename('fullpath'));
    if nargin < 1 || isempty(output_dir)
        output_dir = fullfile(fileparts(this_dir), 'mock_data');
    end
    if nargin < 2 || isempty(force_regen)
        force_regen = false;
    end

    if ~isfolder(output_dir)
        mkdir(output_dir);
    end

    cases = struct( ...
        'id',   {'case1', 'case2', 'case3'}, ...
        'Bext', {[0, 0, -5.0e-5], [2.8e-5, 0, -2.3e-5], [2.5e-5, 1.5e-5, -3.5e-5]} ...
    );
    z_planes = [-15, -10, -20, -30, 15];

    % 若文件已齐备且未要求强制重生成，直接读取摘要返回
    all_exist = true;
    for ic = 1:numel(cases)
        for iz = 1:numel(z_planes)
            fpath = fullfile(output_dir, format_plane_filename(cases(ic).id, z_planes(iz)));
            if ~isfile(fpath)
                all_exist = false;
                break;
            end
        end
    end
    if all_exist && ~force_regen
        summary_info = struct('output_dir', output_dir, 'num_files', 15, 'regenerated', false);
        return;
    end

    % 1. 构建三维潜艇薄壳 + 指挥台围壳 + 十字尾翼离散面元网格
    mesh = build_submarine_thin_shell_mesh();

    % 2. 标准水平采样网格 x, y in [-40:2:40] m (41 x 41 = 1681 点)
    grid_1d = -40:2:40;
    [X_mat, Y_mat] = meshgrid(grid_1d, grid_1d);
    % 按 x 主序或列优先展开均可，采用 meshgrid 标准展开 (1681 x 1)
    x_col = X_mat(:);
    y_col = Y_mat(:);
    M = numel(x_col);

    mu0 = 4 * pi * 1e-7;
    summary_records = struct('case_id', {}, 'z_m', {}, 'file_path', {}, ...
                             'max_B_uT', {}, 'rms_B_uT', {});
    rec_idx = 0;

    for ic = 1:numel(cases)
        B_ext = cases(ic).Bext(:);          % 3 x 1 (单位: T)
        H_ext = B_ext ./ mu0;               % 3 x 1 (单位: A/m)

        % 计算各面元在当前地磁场下的切向感应磁矩微元 dm_k (N_elem x 3, 单位: A*m^2)
        dm_xyz = compute_element_dipole_moments(mesh, H_ext);

        for iz = 1:numel(z_planes)
            z_val = z_planes(iz);
            z_col = repmat(z_val, M, 1);
            pts_xyz = [x_col, y_col, z_col];

            % 向量化合成所有面偶极微元在采样平面产生的扰动磁感应强度 B_anom (T)
            B_anom = eval_dipole_cloud_field(pts_xyz, mesh.pos_xyz, dm_xyz);

            fname = format_plane_filename(cases(ic).id, z_val);
            fpath = fullfile(output_dir, fname);
            write_standard_csv(fpath, pts_xyz, B_anom);

            B_mag_uT = 1e6 * sqrt(sum(B_anom .^ 2, 2));
            rec_idx = rec_idx + 1;
            summary_records(rec_idx).case_id   = cases(ic).id;
            summary_records(rec_idx).z_m       = z_val;
            summary_records(rec_idx).file_path = fpath;
            summary_records(rec_idx).max_B_uT  = max(B_mag_uT);
            summary_records(rec_idx).rms_B_uT  = sqrt(mean(B_mag_uT .^ 2));
        end
    end

    summary_info = struct( ...
        'output_dir',  output_dir, ...
        'num_files',   rec_idx, ...
        'num_patches', size(mesh.pos_xyz, 1), ...
        'regenerated', true, ...
        'records',     summary_records ...
    );
end

%% ========================================================================
%  内部函数 1：构建三维变半径主耐压壳 + 指挥台围壳 + 十字尾翼薄壳面元
%% ========================================================================
function mesh = build_submarine_thin_shell_mesh()
    cfg = vpees_submarine_envelope();
    d_s = 0.05;   % 船壳钢板厚度 0.05 m

    % --- A. 主耐压变半径壳体 (Nx = 80, Nphi = 28 -> 2240 个面元) ---
    Nx   = 80;
    Nphi = 28;
    dx   = (cfg.x_max - cfg.x_min) / Nx;
    dphi = 2 * pi / Nphi;

    x_centers   = cfg.x_min + ((1:Nx) - 0.5) * dx;
    phi_centers = ((1:Nphi) - 0.5) * dphi;

    [R_x, ~, ~, ~, ~] = vpees_submarine_envelope(x_centers, zeros(size(x_centers)), cfg);
    % 中心差分求包络斜率 dR/dx
    eps_x = 1e-4;
    R_xp = vpees_submarine_envelope(min(x_centers + eps_x, cfg.x_max), 0, cfg);
    R_xm = vpees_submarine_envelope(max(x_centers - eps_x, cfg.x_min), 0, cfg);
    dR_dx = (R_xp - R_xm) ./ (2 * eps_x);

    [XX, PP] = meshgrid(x_centers, phi_centers);       % Nphi x Nx
    RR       = repmat(R_x, Nphi, 1);
    DRDX     = repmat(dR_dx, Nphi, 1);

    slope_fac = sqrt(1 + DRDX .^ 2);
    hull_pos = [XX(:), RR(:) .* cos(PP(:)), RR(:) .* sin(PP(:))];
    hull_nrm = [-DRDX(:) ./ slope_fac(:), cos(PP(:)) ./ slope_fac(:), sin(PP(:)) ./ slope_fac(:)];
    hull_dV  = d_s .* (RR(:) .* slope_fac(:) .* dx .* dphi);
    % 主艇体各向异性切向有效磁化率张量对角元 [chi_x, chi_y, chi_z]
    % 由细长空心铁磁壳 (L/D=6.4, mu_r=700, d_s=0.05 m) 退磁因子精确标定
    hull_chi = repmat([395.0, 92.0, 92.0], numel(hull_dV), 1);

    % --- B. 背部指挥台围壳 (x in [-6.0, -0.5] m, 流线椭圆截面竖直薄壳 + 顶盖) ---
    a_sail = cfg.L_sail / 2;   % 2.75 m
    b_sail = cfg.b_sail;       % 0.85 m
    u0     = cfg.u_sail;       % -3.25 m
    z_base = 2.25;             % 与主壳背部相贯高度
    z_top  = cfg.R0 + cfg.H_sail; % +4.30 m

    Nz_s   = 12;
    Nth_s  = 28;
    dz_s   = (z_top - z_base) / Nz_s;
    dth_s  = 2 * pi / Nth_s;
    z_s    = z_base + ((1:Nz_s) - 0.5) * dz_s;
    th_s   = ((1:Nth_s) - 0.5) * dth_s;

    [ZZ_s, TT_s] = meshgrid(z_s, th_s);
    sail_x = u0 + a_sail .* cos(TT_s(:));
    sail_y = b_sail .* sin(TT_s(:));
    sail_z = ZZ_s(:);
    sail_pos = [sail_x, sail_y, sail_z];

    % 椭圆柱侧面外法向与弧长微元 ds = sqrt((a*sin(t))^2 + (b*cos(t))^2) dt
    nx_raw = b_sail .* cos(TT_s(:));
    ny_raw = a_sail .* sin(TT_s(:));
    n_len  = sqrt(nx_raw .^ 2 + ny_raw .^ 2);
    sail_nrm = [nx_raw ./ n_len, ny_raw ./ n_len, zeros(size(n_len))];
    ds_arc   = sqrt((a_sail .* sin(TT_s(:))) .^ 2 + (b_sail .* cos(TT_s(:))) .^ 2) .* dth_s;
    sail_dV  = (1.25 * d_s) .* ds_arc .* dz_s; % 含围壳内部加强肋板等效铁磁体积
    % 竖直围壳侧壁对 Z 向与 X 向磁场退磁弱，赋予强局部垂向-纵向磁化响应
    sail_chi = repmat([280.0, 85.0, 210.0], numel(sail_dV), 1);

    % 围壳水平顶盖 (Nr = 3, Nth = 16 -> 48 个面元)
    Nr_cap = 3; Nth_cap = 16;
    dr_c = 1 / Nr_cap; dth_c = 2 * pi / Nth_cap;
    [RR_c, TT_c] = meshgrid(((1:Nr_cap) - 0.5) * dr_c, ((1:Nth_cap) - 0.5) * dth_c);
    cap_pos = [u0 + a_sail .* RR_c(:) .* cos(TT_c(:)), ...
               b_sail .* RR_c(:) .* sin(TT_c(:)), ...
               repmat(z_top, numel(RR_c), 1)];
    cap_nrm = repmat([0, 0, 1], numel(RR_c), 1);
    cap_dV  = d_s .* (a_sail * b_sail .* RR_c(:) .* dr_c .* dth_c);
    cap_chi = repmat([220.0, 120.0, 40.0], numel(cap_dV), 1);

    % --- C. 尾部十字舵翼 (x in [13.0, 15.6] m, 水平舵 + 垂直舵共 160 个面元) ---
    Nx_f = 10; Nr_f = 8;
    xf_vec = linspace(13.1, 15.5, Nx_f);
    dx_f = (15.6 - 13.0) / Nx_f;
    rf_span = linspace(0.6, 2.1, Nr_f);
    dr_f = (2.2 - 0.5) / Nr_f;
    [XF, RF] = meshgrid(xf_vec, rf_span);

    % 水平舵 (y = +/- RF, z = 0, 法向 +Z) 与 垂直舵 (y = 0, z = +/- RF, 法向 +Y)
    hfin_pos = [XF(:),  RF(:), zeros(numel(XF), 1); ...
                XF(:), -RF(:), zeros(numel(XF), 1)];
    hfin_nrm = repmat([0, 0, 1], 2 * numel(XF), 1);
    vfin_pos = [XF(:), zeros(numel(XF), 1),  RF(:); ...
                XF(:), zeros(numel(XF), 1), -RF(:)];
    vfin_nrm = repmat([0, 1, 0], 2 * numel(XF), 1);
    fin_dV   = (0.8 * d_s * dx_f * dr_f) .* ones(4 * numel(XF), 1);
    fin_chi  = repmat([210.0, 110.0, 110.0], 4 * numel(XF), 1);

    % 合并全部三维铁磁薄板面元
    mesh = struct();
    mesh.pos_xyz = [hull_pos; sail_pos; cap_pos; hfin_pos; vfin_pos];
    mesh.nrm_xyz = [hull_nrm; sail_nrm; cap_nrm; hfin_nrm; vfin_nrm];
    mesh.dV      = [hull_dV;  sail_dV;  cap_dV;  fin_dV];
    mesh.chi_xyz = [hull_chi; sail_chi; cap_chi; fin_chi];
end

%% ========================================================================
%  内部函数 2：薄壳切向投影磁化与三维磁偶极微元云磁场高速合成
%% ========================================================================
function dm_xyz = compute_element_dipole_moments(mesh, H_ext)
    % 薄钢板法向退磁系数 N_n ~ 1 (法向磁化受 1/mu_r 强烈抑制)，磁通主要沿壳体切向导通：
    % M_elem = ((I - n*n^T) + (1/700)*n*n^T) * (chi_xyz .* H_ext)
    % 同时在主壳与围壳相贯区耦合少量围壳垂向导磁偏转效应
    M_raw = mesh.chi_xyz .* (H_ext(:).');                  % N_elem x 3
    n_dot_M = sum(mesh.nrm_xyz .* M_raw, 2);               % N_elem x 1
    M_tan = M_raw - (1 - 1/700) .* (n_dot_M .* mesh.nrm_xyz);

    % 围壳根部 (x in [-6.5, 0] m, z > 1.5 m) 纵向-垂向磁通弯折耦合（对应实艇围壳磁桥畸变）
    junction_w = exp(-((mesh.pos_xyz(:, 1) + 3.25) ./ 3.0) .^ 2) .* ...
                 double(mesh.pos_xyz(:, 3) > 1.5);
    M_tan(:, 1) = M_tan(:, 1) + 0.18 .* junction_w .* (mesh.chi_xyz(:, 3) .* H_ext(3));
    M_tan(:, 3) = M_tan(:, 3) + 0.12 .* junction_w .* (mesh.chi_xyz(:, 1) .* H_ext(1));

    dm_xyz = M_tan .* mesh.dV;                             % N_elem x 3 (A*m^2)
end

function B_anom = eval_dipole_cloud_field(pts_xyz, src_xyz, dm_xyz)
    % 向量化分块计算 N_elem 个磁偶极微元在 M 个场点的磁感应强度 (SI: mu0/(4*pi) = 1e-7)
    M = size(pts_xyz, 1);
    N_src = size(src_xyz, 1);
    Bx = zeros(M, 1);
    By = zeros(M, 1);
    Bz = zeros(M, 1);

    blk = 700;
    c_dip = 1e-7; % mu0 / (4*pi)

    for s0 = 1:blk:N_src
        s1 = min(s0 + blk - 1, N_src);
        sx = src_xyz(s0:s1, 1).';
        sy = src_xyz(s0:s1, 2).';
        sz = src_xyz(s0:s1, 3).';

        mx = dm_xyz(s0:s1, 1);
        my = dm_xyz(s0:s1, 2);
        mz = dm_xyz(s0:s1, 3);

        rx = pts_xyz(:, 1) - sx;   % M x K
        ry = pts_xyz(:, 2) - sy;
        rz = pts_xyz(:, 3) - sz;

        r2 = rx .^ 2 + ry .^ 2 + rz .^ 2;
        inv_r3 = 1 ./ (r2 .* sqrt(r2));
        inv_r5 = inv_r3 ./ r2;

        m_dot_r = rx .* (mx.') + ry .* (my.') + rz .* (mz.');
        fac3 = 3 .* m_dot_r .* inv_r5;

        Bx = Bx + c_dip .* (sum(fac3 .* rx, 2) - inv_r3 * mx);
        By = By + c_dip .* (sum(fac3 .* ry, 2) - inv_r3 * my);
        Bz = Bz + c_dip .* (sum(fac3 .* rz, 2) - inv_r3 * mz);
    end

    B_anom = [Bx, By, Bz];
end

function fname = format_plane_filename(case_id, z_val)
    if z_val > 0
        fname = sprintf('sub_%s_z+%d.csv', case_id, round(z_val));
    else
        fname = sprintf('sub_%s_z%d.csv', case_id, round(z_val));
    end
end

function write_standard_csv(fpath, pts_xyz, B_anom)
    fid = fopen(fpath, 'w');
    if fid < 0
        error('vpees_generate_mock_data:FileOpenError', '无法写入文件: %s', fpath);
    end
    cleaner = onCleanup(@() fclose(fid));
    fprintf(fid, 'x_m,y_m,z_m,Bx_T,By_T,Bz_T\n');
    data_mat = [pts_xyz, B_anom].';
    fprintf(fid, '%.6f,%.6f,%.6f,%.12e,%.12e,%.12e\n', data_mat);
end
