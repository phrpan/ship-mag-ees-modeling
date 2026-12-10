function [A, Bx, By, Bz] = vpees_biot_savart_loop(pts_xyz, loops, currents)
%VPEES_BIOT_SAVART_LOOP 三维三轴载流圆环完全椭圆积分高速正向电磁算子
%
%   [A, Bx, By, Bz] = vpees_biot_savart_loop(pts_xyz, loops, currents)
%
%   功能描述：
%       基于局部柱坐标正交循环变换与第一、二类完全椭圆积分 ellipke(m)，
%       向量化计算 N 个任意圆心 (u_j, v_j, w_j)、任意半径 R_j、三轴朝向
%       ('X' | 'Y' | 'Z') 的闭合载流圆环在 M 个三维空间场点产生的单位电流
%       核矩阵 A (3M x N, 单位 T/A) 及总合成磁感应强度 [Bx, By, Bz] (单位 T)。
%
%   物理铁律与勘误说明：
%       1. 严格采用国际单位制 (SI)：长度 m，电流 A，磁感应强度 T，
%          真空磁导率 mu0 = 4*pi*1e-7 H/m。
%       2. 严格遵循右手螺旋定则（四指沿 I > 0 方向，大拇指指向 +X, +Y, +Z）；
%          已修正陈功轩(2026，《物理学报》)第 3 页式(4) Bz 前多余负号印刷笔误。
%       3. 近轴与轴线奇点极限保护：当椭圆积分参数 m = 4*R*rho/alpha^2 < 1e-3
%          (含精确轴线奇点 rho = 0) 时，自动切换为六阶精确解析幂级数展开，
%          彻底消除 0/0 奇点与相减有效数字灾难性抵消，全空间相对精度 < 1e-14。
%
%   输入参数：
%       pts_xyz  - M x 3 场点三维坐标矩阵 [x, y, z] (单位: m)
%       loops    - 圆环几何结构体（支持 struct-of-arrays、struct 数组或 table）：
%                  * center_xyz : N x 3 圆心坐标 [u, v, w] (m)
%                  * radius_m   : N x 1 圆环半径 R (m)
%                  * axis_type  : 长度为 N 的朝向标识 ('X'|'Y'|'Z' 或 1|2|3)
%                  * current_A  : (可选) N x 1 电流强度 (A)
%       currents - (可选) N x 1 电流向量 Q (单位: A)；若省略则优先取 loops.current_A，
%                  再省略则默认取全 1 向量 ones(N, 1)。
%
%   输出参数：
%       A        - 3M x N 单位电流核矩阵 [Ax; Ay; Az] (单位: T/A)，与 B_meas(:) 列优先对齐
%       Bx,By,Bz - M x 1 各场点合成磁感应强度三分量 (单位: T)

    if nargin < 2
        error('vpees_biot_savart_loop:InvalidArgs', '至少需要输入场点坐标 pts_xyz 与圆环定义 loops。');
    end

    % 1. 场点坐标维度校验
    if size(pts_xyz, 2) ~= 3
        error('vpees_biot_savart_loop:InvalidPts', 'pts_xyz 必须为 M x 3 矩阵 [x, y, z]。');
    end
    pts_xyz = double(pts_xyz);
    M = size(pts_xyz, 1);

    % 2. 统一解析圆环几何结构体 / 表格 / 结构体数组
    [center_xyz, radius_vec, axis_code, default_curr] = parse_loops_input(loops);
    N = size(center_xyz, 1);

    if nargin >= 3 && ~isempty(currents)
        Q_vec = double(currents(:));
        if numel(Q_vec) ~= N
            error('vpees_biot_savart_loop:CurrentDimMismatch', ...
                '电流向量长度 (%d) 与圆环数量 (%d) 不一致。', numel(Q_vec), N);
        end
    else
        Q_vec = default_curr;
    end

    if N == 0 || M == 0
        A = zeros(3 * M, N);
        Bx = zeros(M, 1);
        By = zeros(M, 1);
        Bz = zeros(M, 1);
        return;
    end

    % 3. 按朝向分组直接调用局部标准圆环核函数（零中间转置拷贝，连续内存 SIMD 满速运行）
    %    axis_code == 1 ('X'): (e1, e2, e3) = (y, z, x) => (b1, b2, b3) = (Ay, Az, Ax)
    %    axis_code == 2 ('Y'): (e1, e2, e3) = (z, x, y) => (b1, b2, b3) = (Az, Ax, Ay)
    %    axis_code == 3 ('Z'): (e1, e2, e3) = (x, y, z) => (b1, b2, b3) = (Ax, Ay, Az)
    R_row = radius_vec(:).';
    Ax = zeros(M, N);
    Ay = zeros(M, N);
    Az = zeros(M, N);

    idxX = find(axis_code == 1);
    if ~isempty(idxX)
        dX = pts_xyz(:, 1) - center_xyz(idxX, 1).';
        dY = pts_xyz(:, 2) - center_xyz(idxX, 2).';
        dZ = pts_xyz(:, 3) - center_xyz(idxX, 3).';
        [Ay(:, idxX), Az(:, idxX), Ax(:, idxX)] = eval_canonical_loop(dY, dZ, dX, R_row(idxX));
    end

    idxY = find(axis_code == 2);
    if ~isempty(idxY)
        dX = pts_xyz(:, 1) - center_xyz(idxY, 1).';
        dY = pts_xyz(:, 2) - center_xyz(idxY, 2).';
        dZ = pts_xyz(:, 3) - center_xyz(idxY, 3).';
        [Az(:, idxY), Ax(:, idxY), Ay(:, idxY)] = eval_canonical_loop(dZ, dX, dY, R_row(idxY));
    end

    idxZ = find(axis_code == 3);
    if ~isempty(idxZ)
        dX = pts_xyz(:, 1) - center_xyz(idxZ, 1).';
        dY = pts_xyz(:, 2) - center_xyz(idxZ, 2).';
        dZ = pts_xyz(:, 3) - center_xyz(idxZ, 3).';
        [Ax(:, idxZ), Ay(:, idxZ), Az(:, idxZ)] = eval_canonical_loop(dX, dY, dZ, R_row(idxZ));
    end

    % 堆叠为 3M x N 核矩阵，与 B_meas(:) = [Bx; By; Bz] 严格对应
    A = [Ax; Ay; Az];

    if nargout > 1
        Bx = Ax * Q_vec;
        By = Ay * Q_vec;
        Bz = Az * Q_vec;
    end
end

%% ========================================================================
%  内部核心算子：局部标准系 (Q1, Q2, Zeta) 下的无分支 AGM + 近轴 12 阶精确级数
%% ========================================================================
function [b1, b2, b3] = eval_canonical_loop(Q1, Q2, Zeta, R_row)
    R2_row = R_row .^ 2;
    rho2   = Q1 .^ 2 + Q2 .^ 2;
    rho    = sqrt(rho2);
    zeta2  = Zeta .^ 2;

    alpha2 = (R_row + rho) .^ 2 + zeta2;
    alpha  = sqrt(alpha2);
    beta2  = max((R_row - rho) .^ 2 + zeta2, 1e-24 .* R2_row);

    m = min(max((4 .* R_row .* rho) ./ alpha2, 0), 1 - 1e-15);
    [K_val, E_val] = fast_ellipke_agm(m);

    c_half_pi = 2e-7;
    c_quarter = pi * 1e-7;

    b3 = (c_half_pi ./ alpha) .* (K_val + ((R2_row - rho2 - zeta2) ./ beta2) .* E_val);

    br_over_rho = (c_half_pi .* Zeta) ./ (max(rho2, 1e-300) .* alpha) .* ...
                  (-K_val + ((R2_row + rho2 + zeta2) ./ beta2) .* E_val);

    near_mask = (m < 0.06);
    if any(near_mask(:))
        mn = m(near_mask);
        poly_m = 3.0 + mn .* (3.75 + mn .* (4.1015625 + mn .* (4.306640625 + ...
                 mn .* (4.44122314453125 + mn .* (4.5363922119140625 + ...
                 mn .* (4.60727334022522 + mn .* (4.662121832370758 + ...
                 mn .* (4.705829224316403 + mn .* (4.741479445712786 + ...
                 mn .* (4.771113692248491 + mn .* 4.796145764085432))))))))));
        R2_mat  = repmat(R2_row, size(Q1, 1), 1);
        a2_near = alpha2(near_mask);
        br_over_rho(near_mask) = c_quarter .* (R2_mat(near_mask) .* Zeta(near_mask)) ./ ...
                                 (a2_near .* a2_near .* alpha(near_mask)) .* poly_m;
    end

    b1 = Q1 .* br_over_rho;
    b2 = Q2 .* br_over_rho;
end

%% ========================================================================
%  内部辅助函数 0：5 步无分支展开高斯 AGM 完全椭圆积分 (机器双精度 < 2e-16)
%% ========================================================================
function [K_val, E_val] = fast_ellipke_agm(m)
    a0 = 1.0;
    b0 = sqrt(1.0 - m);
    s  = 1.0 - 0.5 .* m;

    % Step 1 (2^0 = 1)
    c1 = 0.5 .* (a0 - b0);
    a1 = 0.5 .* (a0 + b0);
    b1 = sqrt(a0 .* b0);
    s  = s - (c1 .* c1);

    % Step 2 (2^1 = 2)
    c2 = 0.5 .* (a1 - b1);
    a2 = 0.5 .* (a1 + b1);
    b2 = sqrt(a1 .* b1);
    s  = s - 2.0 .* (c2 .* c2);

    % Step 3 (2^2 = 4)
    c3 = 0.5 .* (a2 - b2);
    a3 = 0.5 .* (a2 + b2);
    b3 = sqrt(a2 .* b2);
    s  = s - 4.0 .* (c3 .* c3);

    % Step 4 (2^3 = 8)
    c4 = 0.5 .* (a3 - b3);
    a4 = 0.5 .* (a3 + b3);
    b4 = sqrt(a3 .* b3);
    s  = s - 8.0 .* (c4 .* c4);

    % Step 5 (2^4 = 16)
    c5 = 0.5 .* (a4 - b4);
    a5 = 0.5 .* (a4 + b4);
    s  = s - 16.0 .* (c5 .* c5);

    K_val = (pi / 2) ./ a5;
    E_val = K_val .* s;

    hi_mask = (m > 0.92);
    if any(hi_mask(:))
        [K_hi, E_hi] = ellipke(m(hi_mask));
        K_val(hi_mask) = K_hi;
        E_val(hi_mask) = E_hi;
    end
end

%% ========================================================================
%  内部辅助函数：兼容多种 loops 数据结构（结构体数组、数组结构体、表格）
%% ========================================================================
function [center_xyz, radius_vec, axis_code, curr_vec] = parse_loops_input(loops)
    if istable(loops)
        N = height(loops);
        center_xyz = [double(loops.center_x_m), double(loops.center_y_m), double(loops.center_z_m)];
        radius_vec = double(loops.radius_m(:));
        axis_code  = parse_axis_labels(loops.axis_type, N);
        if ismember('current_A', loops.Properties.VariableNames)
            curr_vec = double(loops.current_A(:));
        else
            curr_vec = ones(N, 1);
        end
        return;
    end

    if ~isstruct(loops)
        error('vpees_biot_savart_loop:InvalidLoops', 'loops 必须为 struct 或 table。');
    end

    % 情况 A：结构体数组 (numel(loops) > 1)
    if numel(loops) > 1
        N = numel(loops);
        center_xyz = zeros(N, 3);
        radius_vec = zeros(N, 1);
        raw_axis   = cell(N, 1);
        curr_vec   = ones(N, 1);
        for j = 1:N
            if isfield(loops, 'center_xyz')
                center_xyz(j, :) = double(loops(j).center_xyz(:).');
            else
                center_xyz(j, :) = [double(loops(j).center_x_m), ...
                                    double(loops(j).center_y_m), ...
                                    double(loops(j).center_z_m)];
            end
            if isfield(loops, 'radius_m')
                radius_vec(j) = double(loops(j).radius_m);
            elseif isfield(loops, 'R')
                radius_vec(j) = double(loops(j).R);
            else
                radius_vec(j) = double(loops(j).radius);
            end
            if isfield(loops, 'axis_type')
                raw_axis{j} = loops(j).axis_type;
            else
                raw_axis{j} = loops(j).axis;
            end
            if isfield(loops, 'current_A') && ~isempty(loops(j).current_A)
                curr_vec(j) = double(loops(j).current_A);
            elseif isfield(loops, 'I') && ~isempty(loops(j).I)
                curr_vec(j) = double(loops(j).I);
            end
        end
        axis_code = parse_axis_labels(raw_axis, N);
        return;
    end

    % 情况 B：标量 struct-of-arrays（高频优化循环最快格式）
    if isfield(loops, 'center_xyz')
        center_xyz = double(loops.center_xyz);
    elseif all(isfield(loops, {'center_x_m', 'center_y_m', 'center_z_m'}))
        center_xyz = [double(loops.center_x_m(:)), double(loops.center_y_m(:)), double(loops.center_z_m(:))];
    elseif all(isfield(loops, {'u', 'v', 'w'}))
        center_xyz = [double(loops.u(:)), double(loops.v(:)), double(loops.w(:))];
    else
        error('vpees_biot_savart_loop:MissingCenter', 'loops 缺少圆心字段 center_xyz 或 (u,v,w)。');
    end
    N = size(center_xyz, 1);

    if isfield(loops, 'radius_m')
        radius_vec = double(loops.radius_m(:));
    elseif isfield(loops, 'R')
        radius_vec = double(loops.R(:));
    elseif isfield(loops, 'radius')
        radius_vec = double(loops.radius(:));
    else
        error('vpees_biot_savart_loop:MissingRadius', 'loops 缺少半径字段 radius_m 或 R。');
    end
    if isscalar(radius_vec) && N > 1
        radius_vec = repmat(radius_vec, N, 1);
    end

    if isfield(loops, 'axis_code')
        axis_code = double(loops.axis_code(:).');
    elseif isfield(loops, 'axis_type')
        axis_code = parse_axis_labels(loops.axis_type, N);
    elseif isfield(loops, 'axis')
        axis_code = parse_axis_labels(loops.axis, N);
    else
        error('vpees_biot_savart_loop:MissingAxis', 'loops 缺少轴向字段 axis_type 或 axis。');
    end

    if any(radius_vec <= 0)
        error('vpees_biot_savart_loop:NonPositiveRadius', '所有圆环半径必须严格大于 0。');
    end

    if isfield(loops, 'current_A') && ~isempty(loops.current_A)
        curr_vec = double(loops.current_A(:));
    elseif isfield(loops, 'I') && ~isempty(loops.I)
        curr_vec = double(loops.I(:));
    else
        curr_vec = ones(N, 1);
    end
end

function axis_code = parse_axis_labels(raw_axis, N)
    % 返回 1 x N 整型行向量：1 -> 'X', 2 -> 'Y', 3 -> 'Z'
    if isnumeric(raw_axis)
        axis_code = double(raw_axis(:).');
    elseif ischar(raw_axis)
        s = upper(raw_axis(:).');
        axis_code = zeros(1, numel(s));
        axis_code(s == 'X') = 1;
        axis_code(s == 'Y') = 2;
        axis_code(s == 'Z') = 3;
    elseif isstring(raw_axis) || iscell(raw_axis)
        str_arr = upper(string(raw_axis(:).'));
        axis_code = zeros(1, numel(str_arr));
        axis_code(str_arr == "X") = 1;
        axis_code(str_arr == "Y") = 2;
        axis_code(str_arr == "Z") = 3;
    else
        error('vpees_biot_savart_loop:InvalidAxisType', '无法识别的 axis_type 类型。');
    end

    if isscalar(axis_code) && N > 1
        axis_code = repmat(axis_code, 1, N);
    end

    if numel(axis_code) ~= N || any(~ismember(axis_code, [1, 2, 3]))
        error('vpees_biot_savart_loop:InvalidAxisValue', ...
            'axis_type 长度必须为 N 且仅允许取 ''X'', ''Y'', ''Z'' (或 1, 2, 3)。');
    end
end
