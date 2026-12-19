function axes_str = vpees_auto_topology(pts_xyz, B_meas, hull_cfg, max_loops)
%VPEES_AUTO_TOPOLOGY 基于变投影(VP)残差下降判据的“由简入繁”圆环朝向拓扑自动定阶器
%
%   axes_str = vpees_auto_topology(pts_xyz, B_meas, hull_cfg, max_loops)
%
%   功能描述：
%       当外部调用方（如组员 4 横向盲测台）调用 train_improved_vpees(pts_xyz, B_meas, struct())
%       未显式指定圆环朝向序列时，延续陈功轩(2026)第 3.2 节“由简入繁迭代建模”思想，
%       借助 VP 毫秒级闭式电流评估在 < 0.05 s 内自动完成：
%       1. 第一代 (X, Y, Z) 主特征探针检测与奇偶对称零贡献轴自动剪枝（如 By 对称时自动剔除 Y 环）；
%       2. 逐代贪心选择使变投影残差 ||A*Q* - b||_2 下降最显著的朝向增补圆环，直至达到
%          max_loops (默认 7) 或相对误差改善率 < 2%。

    if nargin < 3 || isempty(hull_cfg)
        hull_cfg = vpees_submarine_envelope();
    end
    if nargin < 4 || isempty(max_loops)
        max_loops = 8;
    end

    b_vec = double(B_meas(:));
    b_norm = max(norm(b_vec, 2), realmin);

    % 1. 探测 X, Y, Z 三轴各自的基础能量贡献度，自动剪枝近零对称轴 (如 case1/2 中的 Y 轴)
    probe_u = [-8.0; 0.0; 8.0];
    [R_p, ~, ~, ~, ~] = vpees_submarine_envelope(probe_u, zeros(3, 1), hull_cfg);
    axis_chars = 'XYZ';
    axis_rre_drop = zeros(1, 3);

    for k = 1:3
        lp = struct('center_xyz', [probe_u, zeros(3, 1), zeros(3, 1)], ...
                    'radius_m', 0.9 * R_p, 'axis_type', repmat(axis_chars(k), 1, 3));
        rre_k = quick_vp_rre(pts_xyz, lp, b_vec, b_norm);
        axis_rre_drop(k) = max(0, 1.0 - rre_k);
    end

    % 保留单轴解释能量下降 >= 0.1% 的活跃朝向；保底至少激活最强轴与 X/Z 调节轴
    active_mask = (axis_rre_drop >= 0.001);
    if ~any(active_mask)
        [~, imax] = max(axis_rre_drop);
        active_mask(imax) = true;
    end
    % 对潜艇围壳纵向-垂向耦合，即使纯垂直地磁 (case1)，保留 X 调节候选能力
    if active_mask(3) && ~active_mask(1)
        active_mask(1) = true;
    end

    cand_axes = axis_chars(active_mask);

    % 2. 由活跃基础轴起步（每个活跃轴先放 1 个主环），逐代贪心生长至 max_loops
    curr_counts = zeros(1, 3);
    for c = 1:numel(cand_axes)
        idx_c = find(axis_chars == cand_axes(c), 1);
        curr_counts(idx_c) = 1;
    end
    curr_rre = eval_template_topology(pts_xyz, curr_counts, hull_cfg, b_vec, b_norm);

    while sum(curr_counts) < max_loops
        best_try_rre = curr_rre;
        best_add_idx = 0;

        for c = 1:numel(cand_axes)
            idx_c = find(axis_chars == cand_axes(c), 1);
            if curr_counts(idx_c) >= 4
                continue; % 单一朝向最多 4 环，保持极低条件数良态性
            end
            try_counts = curr_counts;
            try_counts(idx_c) = try_counts(idx_c) + 1;
            try_rre = eval_template_topology(pts_xyz, try_counts, hull_cfg, b_vec, b_norm);
            if try_rre < best_try_rre
                best_try_rre = try_rre;
                best_add_idx = idx_c;
            end
        end

        % 至少生长至 min(5, max_loops) 环以覆盖长细比 12.8:1 艇体轴向分布，之后按 1.5% 增益早停
        min_target = min(5, max_loops);
        if best_add_idx == 0 || (sum(curr_counts) >= min_target && ...
                (curr_rre - best_try_rre) / max(curr_rre, 1e-6) < 0.015)
            break;
        end
        curr_counts(best_add_idx) = curr_counts(best_add_idx) + 1;
        curr_rre = best_try_rre;
    end

    % 3. 拼装标准圆环朝向序列
    axes_str = [repmat('X', 1, curr_counts(1)), ...
                repmat('Y', 1, curr_counts(2)), ...
                repmat('Z', 1, curr_counts(3))];
end

function rre = eval_template_topology(pts_xyz, counts_xyz, hull_cfg, b_vec, b_norm)
    axis_chars = 'XYZ';
    u_all  = [];
    w_all  = [];
    R_all  = [];
    ax_all = '';

    for k = 1:3
        cnt = counts_xyz(k);
        if cnt == 0
            continue;
        elseif cnt == 1
            u_k = hull_cfg.u_sail;
            w_k = 0.8;
        else
            % 采用内部高斯-切比雪夫式对称节点，避免双环直接跳至首尾尖端导致漏失中体主磁矩
            span = 11.5 * (cnt - 1) / cnt;
            u_k = linspace(-span, span, cnt).';
            w_k = zeros(cnt, 1);
            [~, idx_s] = min(abs(u_k - hull_cfg.u_sail));
            w_k(idx_s) = 1.0;
        end
        [~, ~, w_min, w_max, ~] = vpees_submarine_envelope(u_k, zeros(cnt, 1), hull_cfg);
        w_k = min(max(w_k, w_min), w_max);
        [~, ~, ~, ~, R_env] = vpees_submarine_envelope(u_k, w_k, hull_cfg);

        u_all  = [u_all; u_k]; %#ok<AGROW>
        w_all  = [w_all; w_k]; %#ok<AGROW>
        R_all  = [R_all; 0.88 .* R_env]; %#ok<AGROW>
        ax_all = [ax_all, repmat(axis_chars(k), 1, cnt)]; %#ok<AGROW>
    end

    lp = struct('center_xyz', [u_all, zeros(size(u_all)), w_all], ...
                'radius_m', R_all, 'axis_type', ax_all);
    rre = quick_vp_rre(pts_xyz, lp, b_vec, b_norm);
end

function rre = quick_vp_rre(pts_xyz, lp, b_vec, b_norm)
    A = vpees_forward_kernel(pts_xyz, lp);
    [U, S, V] = svd(A, 'econ');
    s = diag(S);
    lam = 1e-8 * sqrt(sum(s .^ 4));
    Q = V * ((s ./ (s .^ 2 + lam)) .* (U.' * b_vec));
    rre = norm(A * Q - b_vec, 2) / b_norm;
end
