function [eval_out, xi_repaired] = vpees_varpro_eval(xi, prob)
%VPEES_VARPRO_EVAL 变投影(Variable Projection)超立方体解码、薄SVD闭式电流消元与软惩罚目标计算
%
%   [eval_out, xi_repaired] = vpees_varpro_eval(xi, prob)
%
%   核心数学流程：
%       1. 对称破缺解码：将单位超立方体编码 xi in [0, 1]^D 按同朝向圆环组沿轴向坐标 u
%          升序排列，彻底消除同类圆环 K! 阶置换简并与高斯变异交叉坍缩；
%       2. 几何包络投影：
%          - M1: u_j 投影至 1 m 互异整数网格 [-16, 16] cap Z, R_j = 2.5 m, w_j = 0;
%          - M2: u_j 连续, R_j in [R_min, R_hull(u_j)], w_j = 0;
%          - M3: u_j 连续, w_j in [w_min(u_j), w_max(u_j)], R_j in [R_min, R_env(u_j, w_j)];
%       3. 薄奇异值分解 (Thin-SVD) 一举三得解析求解：
%          A(theta) = U * Sigma * V^T  (3M x N, N <= 8)
%          lambda(theta) = lambda0 * ||A^T A||_F = lambda0 * sqrt(sum(s_k^4))
%          Q*(theta) = V * diag(s_k / (s_k^2 + lambda)) * (U^T * b)
%          kappa_2(A) = s_1 / s_N
%       4. 跨工况尺度不变条件数对数铰链软惩罚：
%          J_VP(theta) = F_fit(theta) + (1e16 * ||b||_2^2) * beta_kappa * max(0, log10(kappa_2 / kappa_th))^2

    xi = min(max(double(xi(:)), 0.0), 1.0);
    N  = prob.num_loops;
    lvl = upper(prob.ablation_level);

    % 1. 拆分编码分量并按同朝向组执行轴向升序重排（消除置换简并）
    switch lvl
        case {'M0', 'M1'}
            xi_u = xi(1:N);
            xi_R = ones(N, 1);
            xi_w = zeros(N, 1);
        case 'M2'
            xi_u = xi(1:N);
            xi_R = xi((N+1):(2*N));
            xi_w = zeros(N, 1);
        case 'M3'
            xi_u = xi(1:N);
            xi_R = xi((N+1):(2*N));
            xi_w = xi((2*N+1):(3*N));
        otherwise
            error('vpees_varpro_eval:UnknownLevel', '未知的消融层级: %s', lvl);
    end

    for ax_id = 1:3
        idx = find(prob.axis_code == ax_id);
        if numel(idx) > 1
            [~, ord] = sort(xi_u(idx), 'ascend');
            xi_u(idx) = xi_u(idx(ord));
            xi_R(idx) = xi_R(idx(ord));
            xi_w(idx) = xi_w(idx(ord));
        end
    end

    % 写回修复后的编码向量
    switch lvl
        case {'M0', 'M1'}
            xi_repaired = xi_u;
        case 'M2'
            xi_repaired = [xi_u; xi_R];
        case 'M3'
            xi_repaired = [xi_u; xi_R; xi_w];
    end

    % 2. 映射至物理空间坐标 (u_j, v_j=0, w_j) 与变半径 R_j
    hcfg = prob.hull_cfg;
    u_raw = hcfg.x_min + xi_u .* (hcfg.x_max - hcfg.x_min);

    if strcmp(lvl, 'M0') || strcmp(lvl, 'M1')
        u_phys = round(u_raw);
        % 保证同朝向圆环在 1 m 整数网格上不发生完全重合退化
        for ax_id = 1:3
            idx = find(prob.axis_code == ax_id);
            if numel(idx) > 1
                u_g = enforce_distinct_integers(u_phys(idx), round(hcfg.x_min), round(hcfg.x_max));
                u_phys(idx) = u_g;
            end
        end
        w_phys = zeros(N, 1);
        R_phys = repmat(hcfg.R0, N, 1);
    elseif strcmp(lvl, 'M2')
        u_phys = u_raw;
        w_phys = zeros(N, 1);
        [R_hull, ~, ~, ~, ~] = vpees_submarine_envelope(u_phys, w_phys, hcfg);
        R_phys = hcfg.R_min + xi_R .* max(0, R_hull - hcfg.R_min);
    else % 'M3' 完整版 VP-EES
        u_phys = u_raw;
        [~, ~, w_min, w_max, ~] = vpees_submarine_envelope(u_phys, zeros(N, 1), hcfg);
        w_phys = w_min + xi_w .* max(0, w_max - w_min);
        [~, ~, ~, ~, R_env] = vpees_submarine_envelope(u_phys, w_phys, hcfg);
        R_phys = hcfg.R_min + xi_R .* max(0, R_env - hcfg.R_min);
    end

    v_phys = zeros(N, 1);
    loops_struct = struct( ...
        'center_xyz', [u_phys, v_phys, w_phys], ...
        'radius_m',   R_phys, ...
        'axis_code',  prob.axis_code, ...
        'axis_type',  prob.axis_type ...
    );

    % 3. 组装单位电流核矩阵 A (3M x N)
    A = vpees_forward_kernel(prob.pts_xyz, loops_struct);

    % 4. 求解内层电流 Q (M0 采用内层随机 EFWA 基准对照；M1/M2/M3 采用薄 SVD 闭式解)
    [U, S, V] = svd(A, 'econ');
    s = diag(S);
    cond_num = s(1) / max(s(end), realmin);

    if strcmp(lvl, 'M0')
        [Q_opt, inner_evals] = solve_inner_current_efwa(A, prob.b_vec, prob.m0_inner_cfg);
    else
        gram_fro = sqrt(sum(s .^ 4));
        lambda   = prob.lambda0 * gram_fro;
        ut_b     = U.' * prob.b_vec;
        Q_opt    = V * ((s ./ (s .^ 2 + lambda)) .* ut_b);
        inner_evals = 1;
    end

    % 5. 计算残差、适应度 F 与对数铰链条件数软惩罚
    res_vec   = A * Q_opt - prob.b_vec;
    sq_err    = sum(res_vec .^ 2);
    fitness_F = 1e16 * sq_err;
    rre_val   = sqrt(sq_err) / max(sqrt(prob.b_norm_sq), realmin);

    if prob.beta_kappa > 0 && cond_num > prob.kappa_th
        log_excess = log10(cond_num / prob.kappa_th);
        pen_term   = (1e16 * prob.b_norm_sq) * prob.beta_kappa * (log_excess ^ 2);
    else
        pen_term   = 0.0;
    end
    obj_J = fitness_F + pen_term;

    loops_struct.current_A = Q_opt;

    eval_out = struct( ...
        'obj_J',           obj_J, ...
        'fitness_F',       fitness_F, ...
        'penalty_F',       pen_term, ...
        'RRE',             rre_val, ...
        'cond_num',        cond_num, ...
        'singular_values', s, ...
        'Q_opt',           Q_opt, ...
        'loops',           loops_struct, ...
        'inner_evals',     inner_evals ...
    );
end

%% ========================================================================
%  辅助函数 1：保证 1 m 整数网格上同朝向圆环互异
%% ========================================================================
function u_g = enforce_distinct_integers(u_in, u_lb, u_ub)
    u_g = sort(round(u_in(:)));
    K = numel(u_g);
    for k = 2:K
        if u_g(k) <= u_g(k - 1)
            u_g(k) = u_g(k - 1) + 1;
        end
    end
    if u_g(K) > u_ub
        u_g(K) = u_ub;
        for k = (K - 1):-1:1
            if u_g(k) >= u_g(k + 1)
                u_g(k) = max(u_lb, u_g(k + 1) - 1);
            end
        end
    end
end

%% ========================================================================
%  辅助函数 2：M0 原论文基准内层增强型烟花算法 (EFWA) 搜连续电流 Q in [-Imax, Imax]^N
%  严格遵循陈功轩(2026) 2.2 节式(9)-(14) 爆炸火花、越界重置、高斯变异与锦标赛选择
%% ========================================================================
function [Q_best, total_evals] = solve_inner_current_efwa(A, b_vec, icfg)
    N_dim = size(A, 2);
    I_max = icfg.I_max;
    N_fw  = icfg.N_fw;
    M_sp  = icfg.M_sp;
    a_lim = icfg.a_lim;
    b_lim = icfg.b_lim;
    A_hat = icfg.A_hat_ratio * (2 * I_max);
    N_gs  = icfg.N_gauss;
    G_max = icfg.G_max;
    eps0  = 1e-30;

    % 随机初始化烟花种群 (N_dim x N_fw)
    X_fw = -I_max + (2 * I_max) .* rand(N_dim, N_fw);
    R_mat = A * X_fw - b_vec;
    f_fw = 1e16 .* sum(R_mat .^ 2, 1); % 1 x N_fw
    total_evals = N_fw;

    [f_best, best_idx] = min(f_fw);
    Q_best = X_fw(:, best_idx);

    for g = 1:G_max
        f_min = min(f_fw);
        f_max = max(f_fw);

        % 式(9)-(11): 爆炸幅度 Ai 与爆炸火花数 Si (含 EFWA 最小爆炸幅度下界保护)
        denom_A = sum(f_fw - f_min) + eps0;
        A_min_g = (2 * I_max) * (0.001 + 0.05 * (1 - g / G_max)^2);
        A_amp   = max(A_hat .* ((f_fw - f_min + eps0) ./ denom_A), A_min_g);

        denom_S = sum(f_max - f_fw) + eps0;
        S_raw   = M_sp .* ((f_max - f_fw + eps0) ./ denom_S);
        S_cnt   = round(S_raw);
        S_cnt   = max(S_cnt, max(1, round(a_lim * M_sp)));
        S_cnt   = min(S_cnt, round(b_lim * M_sp));

        tot_exp = sum(S_cnt);
        parent_idx = repelem(1:N_fw, S_cnt);

        % 式(12)-(13): 向量化产生爆炸火花与越界随机重置
        num_z_exp = randi(N_dim, 1, tot_exp);
        [~, ord_e] = sort(rand(N_dim, tot_exp), 1);
        mask_exp   = (ord_e <= num_z_exp);

        X_exp = X_fw(:, parent_idx) + mask_exp .* (A_amp(parent_idx) .* (2 .* rand(N_dim, tot_exp) - 1));
        oob_e = (X_exp < -I_max) | (X_exp > I_max);
        if any(oob_e(:))
            X_exp(oob_e) = -I_max + (2 * I_max) .* rand(sum(oob_e(:)), 1);
        end

        % 式(14): 向量化产生向全局最优引导的动态衰减高斯变异火花
        sigma_g = 1.0 - 0.85 * (g / G_max);
        src_gs  = randi(N_fw, 1, N_gs);
        num_z_g = randi(N_dim, 1, N_gs);
        [~, ord_g] = sort(rand(N_dim, N_gs), 1);
        mask_gs    = (ord_g <= num_z_g);

        X_src = X_fw(:, src_gs);
        X_gs  = X_src + mask_gs .* ((Q_best - X_src) .* (sigma_g .* randn(N_dim, N_gs)));
        oob_g = (X_gs < -I_max) | (X_gs > I_max);
        if any(oob_g(:))
            X_gs(oob_g) = -I_max + (2 * I_max) .* rand(sum(oob_g(:)), 1);
        end

        % 合并评估适应度（利用矩阵块乘避免标量循环偏慢，保证 M0 对比绝对公平！）
        X_new = [X_exp, X_gs];
        R_new = A * X_new - b_vec;
        f_new = 1e16 .* sum(R_new .^ 2, 1);
        total_evals = total_evals + size(X_new, 2);

        X_all = [X_fw, X_new];
        f_all = [f_fw, f_new];

        [gen_best_f, gen_best_idx] = min(f_all);
        if gen_best_f < f_best
            f_best = gen_best_f;
            Q_best = X_all(:, gen_best_idx);
        end

        % 精英保留 + 锦标赛选择 (k_tour = 2) 组成下一代 N_fw 个烟花
        X_next = zeros(N_dim, N_fw);
        f_next = zeros(1, N_fw);
        X_next(:, 1) = Q_best;
        f_next(1)    = f_best;

        num_cand = size(X_all, 2);
        c1 = randi(num_cand, 1, N_fw - 1);
        c2 = randi(num_cand, 1, N_fw - 1);
        pick = c1;
        swap_m = f_all(c2) < f_all(c1);
        pick(swap_m) = c2(swap_m);

        X_next(:, 2:N_fw) = X_all(:, pick);
        f_next(2:N_fw)    = f_all(pick);

        X_fw = X_next;
        f_fw = f_next;
    end
end
