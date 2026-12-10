function [evals_cell, f_vec, X_repaired, sum_inner_evals] = vpees_varpro_batch_eval(X_mat, prob)
%VPEES_VARPRO_BATCH_EVAL 整代火花批处理向量化变投影评估器（单次批量椭圆积分 + Gram/SVD 混合高精度消元）
%
%   [evals_cell, f_vec, X_repaired, sum_inner_evals] = vpees_varpro_batch_eval(X_mat, prob)
%
%   加速机理：
%       将同一代 P 个候选火花（共 P*N 个载流圆环）合并为单次 vpees_forward_kernel 矩阵调用，
%       消除 P 次 MATLAB 函数分发与小矩阵 ellipke 重复开销；
%       在良态区间 (kappa_2 < 1e4) 采用对称 Gram 矩阵特征分解 + 岭阻尼线性求解，
%       在近奇异区间自动无缝切换至经济型薄奇异值分解 svd(A_k, 'econ')，确保 16 位双精度一致性。

    lvl = upper(prob.ablation_level);
    P   = size(X_mat, 2);

    % M0 模式需按个体顺序调用内层随机 EFWA 以严格保持随机数流一致性
    if strcmp(lvl, 'M0')
        evals_cell = cell(1, P);
        f_vec      = zeros(1, P);
        X_repaired = zeros(size(X_mat));
        sum_inner_evals = 0;
        for p = 1:P
            [ev, xi_rep]      = vpees_varpro_eval(X_mat(:, p), prob);
            X_repaired(:, p)  = xi_rep;
            evals_cell{p}     = ev;
            f_vec(p)          = ev.obj_J;
            sum_inner_evals   = sum_inner_evals + ev.inner_evals;
        end
        return;
    end

    N    = prob.num_loops;
    hcfg = prob.hull_cfg;
    X_in = min(max(double(X_mat), 0.0), 1.0);
    X_repaired = zeros(size(X_in));

    % 1. 批量解码 P 个候选个体的物理几何参数 (P*N 个圆环)
    all_u  = zeros(N, P);
    all_w  = zeros(N, P);
    all_R  = zeros(N, P);

    for p = 1:P
        xi = X_in(:, p);
        if strcmp(lvl, 'M1')
            xi_u = xi(1:N);
            xi_R = ones(N, 1);
            xi_w = zeros(N, 1);
        elseif strcmp(lvl, 'M2')
            xi_u = xi(1:N);
            xi_R = xi((N+1):(2*N));
            xi_w = zeros(N, 1);
        else % 'M3'
            xi_u = xi(1:N);
            xi_R = xi((N+1):(2*N));
            xi_w = xi((2*N+1):(3*N));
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

        if strcmp(lvl, 'M1')
            X_repaired(:, p) = xi_u;
        elseif strcmp(lvl, 'M2')
            X_repaired(:, p) = [xi_u; xi_R];
        else
            X_repaired(:, p) = [xi_u; xi_R; xi_w];
        end

        u_raw = hcfg.x_min + xi_u .* (hcfg.x_max - hcfg.x_min);
        if strcmp(lvl, 'M1')
            u_phys = round(u_raw);
            for ax_id = 1:3
                idx = find(prob.axis_code == ax_id);
                if numel(idx) > 1
                    u_phys(idx) = enforce_distinct_int_local(u_phys(idx), round(hcfg.x_min), round(hcfg.x_max));
                end
            end
            all_u(:, p) = u_phys;
            all_w(:, p) = 0.0;
            all_R(:, p) = hcfg.R0;
        else
            all_u(:, p) = u_raw;
            all_w(:, p) = xi_w; % 暂存归一化 xi_w 供下一步向量化包络映射
            all_R(:, p) = xi_R; % 暂存归一化 xi_R
        end
    end

    if strcmp(lvl, 'M2')
        [R_hull_mat, ~, ~, ~, ~] = vpees_submarine_envelope(all_u, zeros(N, P), hcfg);
        all_R = hcfg.R_min + all_R .* max(0, R_hull_mat - hcfg.R_min);
        all_w = zeros(N, P);
    elseif strcmp(lvl, 'M3')
        [~, ~, w_min_mat, w_max_mat, ~] = vpees_submarine_envelope(all_u, zeros(N, P), hcfg);
        all_w = w_min_mat + all_w .* max(0, w_max_mat - w_min_mat);
        [~, ~, ~, ~, R_env_mat] = vpees_submarine_envelope(all_u, all_w, hcfg);
        all_R = hcfg.R_min + all_R .* max(0, R_env_mat - hcfg.R_min);
    end

    % 2. 单次大矩阵向量化组装 P*N 列核矩阵 A_batch (3M x (P*N))
    if strcmp(lvl, 'M1') && isfield(prob, 'm1_grid_A') && ~isempty(prob.m1_grid_A)
        ax_rep  = repmat(prob.axis_code(:), 1, P);
        col_ids = (ax_rep - 1) .* prob.m1_num_u + (round(all_u) - prob.m1_u_min + 1);
        A_batch = prob.m1_grid_A(:, col_ids(:));
    else
        batch_loops = struct( ...
            'center_xyz', [all_u(:), zeros(P * N, 1), all_w(:)], ...
            'radius_m',   all_R(:), ...
            'axis_code',  repmat(prob.axis_code, 1, P), ...
            'axis_type',  repmat(prob.axis_type, 1, P) ...
        );
        A_batch = vpees_forward_kernel(prob.pts_xyz, batch_loops);
    end

    % 单次 BLAS dgemv 预计算全部候选的 A_k^T * b
    Atb_all = A_batch.' * prob.b_vec; % (P*N) x 1

    % 3. 逐候选极速闭式变投影消元
    evals_cell = cell(1, P);
    f_vec      = zeros(1, P);
    b_vec      = prob.b_vec;
    b_norm_sq  = prob.b_norm_sq;
    b_norm     = max(sqrt(b_norm_sq), realmin);
    eye_N      = eye(N);

    for p = 1:P
        c0 = (p - 1) * N + 1;
        c1 = p * N;
        A_p = A_batch(:, c0:c1);
        g_p = Atb_all(c0:c1);

        G_p = A_p.' * A_p;
        G_sym = 0.5 .* (G_p + G_p.');
        eig_vals = sort(eig(G_sym), 'descend');

        % 良态快速通道 vs 近奇异薄 SVD 精确保护通道
        if eig_vals(end) > 1e-8 * max(eig_vals(1), realmin)
            s = sqrt(max(eig_vals, 0));
            gram_fro = sqrt(sum(eig_vals .^ 2));
            lambda   = prob.lambda0 * gram_fro;
            Q_opt    = (G_sym + lambda .* eye_N) \ g_p;
        else
            [U, S, V] = svd(A_p, 'econ');
            s = diag(S);
            gram_fro = sqrt(sum(s .^ 4));
            lambda   = prob.lambda0 * gram_fro;
            Q_opt    = V * ((s ./ (s .^ 2 + lambda)) .* (U.' * b_vec));
        end

        cond_num  = s(1) / max(s(end), realmin);
        res_vec   = A_p * Q_opt - b_vec;
        sq_err    = sum(res_vec .^ 2);
        fitness_F = 1e16 * sq_err;
        rre_val   = sqrt(sq_err) / b_norm;

        if prob.beta_kappa > 0 && cond_num > prob.kappa_th
            log_excess = log10(cond_num / prob.kappa_th);
            pen_term   = (1e16 * b_norm_sq) * prob.beta_kappa * (log_excess ^ 2);
        else
            pen_term   = 0.0;
        end
        obj_J = fitness_F + pen_term;

        lp_p = struct( ...
            'center_xyz', [all_u(:, p), zeros(N, 1), all_w(:, p)], ...
            'radius_m',   all_R(:, p), ...
            'axis_code',  prob.axis_code, ...
            'axis_type',  prob.axis_type, ...
            'current_A',  Q_opt ...
        );

        evals_cell{p} = struct( ...
            'obj_J',           obj_J, ...
            'fitness_F',       fitness_F, ...
            'penalty_F',       pen_term, ...
            'RRE',             rre_val, ...
            'cond_num',        cond_num, ...
            'singular_values', s, ...
            'Q_opt',           Q_opt, ...
            'loops',           lp_p, ...
            'inner_evals',     1 ...
        );
        f_vec(p) = obj_J;
    end

    sum_inner_evals = P;
end

function u_g = enforce_distinct_int_local(u_in, u_lb, u_ub)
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
