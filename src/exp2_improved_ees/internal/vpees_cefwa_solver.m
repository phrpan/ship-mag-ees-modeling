function [best_eval, best_xi, history] = vpees_cefwa_solver(prob, fwa_cfg)
%VPEES_CEFWA_SOLVER 同源增强型烟花算法 (Continuous / Integer-Grid EFWA) 外层几何寻优器
%
%   [best_eval, best_xi, history] = vpees_cefwa_solver(prob, fwa_cfg)
%
%   算法设计（严格对齐郑少秋等 2013 EFWA 与陈功轩 2026 第 2.2 节式 9-14）：
%       - 统一在归一化单位超立方体 [0, 1]^D 上执行烟花爆炸、越界随机映射、
%         向全局最优引导的动态高斯变异与“精英保留 + 二元锦标赛选择”；
%       - M0 / M1 / M2 / M3 四级消融共享完全一致的种群规模、火花截断参数与选择算子，
%         彻底消除外层启发式算法差异带来的混淆变量。

    lvl = upper(prob.ablation_level);
    N   = prob.num_loops;
    switch lvl
        case {'M0', 'M1'}
            D = N;
        case 'M2'
            D = 2 * N;
        case 'M3'
            D = 3 * N;
        otherwise
            error('vpees_cefwa_solver:InvalidLevel', '不支持的层级: %s', lvl);
    end

    N_fw   = fwa_cfg.N_fw;
    M_sp   = fwa_cfg.M_sp;
    a_lim  = fwa_cfg.a_lim;
    b_lim  = fwa_cfg.b_lim;
    A_hat  = fwa_cfg.A_hat;
    N_gs   = fwa_cfg.N_gauss;
    G_max  = fwa_cfg.G_max;
    eps0   = 1e-30;

    t_start = tic;

    % 1. 初始化第一代烟花种群 (含物理先验均匀轴向种子 + 随机全局探索个体)
    X_fw = build_initial_fireworks(prob, D, N_fw);
    [evals_fw, f_fw, X_fw, init_inner] = vpees_varpro_batch_eval(X_fw, prob);
    tot_outer_evals = N_fw;
    tot_inner_evals = init_inner;

    [best_obj, best_idx] = min(f_fw);
    best_xi   = X_fw(:, best_idx);
    best_eval = evals_fw{best_idx};

    % 记录收敛历史
    history = struct( ...
        'gen',            (0:G_max).', ...
        'best_obj_J',     zeros(G_max + 1, 1), ...
        'best_fitness_F', zeros(G_max + 1, 1), ...
        'best_RRE',       zeros(G_max + 1, 1), ...
        'best_cond_num',  zeros(G_max + 1, 1), ...
        'elapsed_sec',    zeros(G_max + 1, 1), ...
        'outer_evals',    zeros(G_max + 1, 1), ...
        'inner_evals',    zeros(G_max + 1, 1)  ...
    );
    history.best_obj_J(1)     = best_eval.obj_J;
    history.best_fitness_F(1) = best_eval.fitness_F;
    history.best_RRE(1)       = best_eval.RRE;
    history.best_cond_num(1)  = best_eval.cond_num;
    history.elapsed_sec(1)    = toc(t_start);
    history.outer_evals(1)    = tot_outer_evals;
    history.inner_evals(1)    = tot_inner_evals;

    % 2. EFWA 主迭代循环
    for g = 1:G_max
        f_min = min(f_fw);
        f_max = max(f_fw);

        % 式(9): 爆炸半径 Ai（含 EFWA 非线性递减最小爆炸振幅阈值 A_min(g)）
        denom_A = sum(f_fw - f_min) + eps0;
        A_min_g = fwa_cfg.A_min_final + ...
                  (fwa_cfg.A_min_init - fwa_cfg.A_min_final) * ((1 - g / G_max) ^ 2);
        A_amp   = max(A_hat .* ((f_fw - f_min + eps0) ./ denom_A), A_min_g);

        % 式(10)-(11): 爆炸火花数 Si
        denom_S = sum(f_max - f_fw) + eps0;
        S_raw   = M_sp .* ((f_max - f_fw + eps0) ./ denom_S);
        S_cnt   = round(S_raw);
        S_cnt   = max(S_cnt, max(1, round(a_lim * M_sp)));
        S_cnt   = min(S_cnt, round(b_lim * M_sp));

        tot_sparks = sum(S_cnt) + N_gs;
        X_sparks   = zeros(D, tot_sparks);
        ptr = 0;

        max_sub_dims = max(1, ceil(0.55 * D));
        fine_sub_dims = min(D, 3);

        % 式(12)-(13): 爆炸火花与越界随机重置（兼顾多维协同搜索与低维坐标精调）
        for i = 1:N_fw
            xi = X_fw(:, i);
            ai = A_amp(i);
            si = S_cnt(i);
            for j = 1:si
                ptr = ptr + 1;
                sp = xi;
                if mod(j, 2) == 0
                    nz = randi([1, fine_sub_dims]);
                else
                    nz = randi([1, max_sub_dims]);
                end
                dims = randperm(D, nz);
                sp(dims) = sp(dims) + ai .* (2 .* rand(nz, 1) - 1);
                oob = (sp < 0.0) | (sp > 1.0);
                if any(oob)
                    sp(oob) = rand(sum(oob), 1);
                end
                X_sparks(:, ptr) = sp;
            end
        end

        % 式(14): 动态衰减高斯变异火花 (向 best_xi 引导 + 少量围绕 best_xi 的精细微扰)
        sigma_g = 1.0 - 0.85 * (g / G_max);
        for j = 1:N_gs
            ptr = ptr + 1;
            if j <= ceil(0.5 * N_gs)
                src_i = randi(N_fw);
                sp = X_fw(:, src_i);
                nz = randi([1, max_sub_dims]);
                dims = randperm(D, nz);
                sp(dims) = sp(dims) + (best_xi(dims) - sp(dims)) .* (sigma_g .* randn(nz, 1));
            else
                % 围绕当前全局最优个体的精细局部高斯火花
                sp = best_xi;
                nz = randi([1, max(1, ceil(0.35 * D))]);
                dims = randperm(D, nz);
                sp(dims) = sp(dims) + A_min_g .* randn(nz, 1);
            end
            oob = (sp < 0.0) | (sp > 1.0);
            if any(oob)
                sp(oob) = rand(sum(oob), 1);
            end
            X_sparks(:, ptr) = sp;
        end

        % 整代批量向量化变投影评估
        [evals_sp, f_sp, X_sparks, sp_inner] = vpees_varpro_batch_eval(X_sparks, prob);
        tot_outer_evals = tot_outer_evals + tot_sparks;
        tot_inner_evals = tot_inner_evals + sp_inner;

        % 合并父代烟花与子代火花
        X_all     = [X_fw, X_sparks];
        evals_all = [evals_fw, evals_sp];
        f_all     = [f_fw, f_sp];

        [gen_min_f, gen_min_idx] = min(f_all);
        if gen_min_f < best_obj
            best_obj  = gen_min_f;
            best_xi   = X_all(:, gen_min_idx);
            best_eval = evals_all{gen_min_idx};
        end

        % 精英保留 + 二元锦标赛筛选下一代烟花种群
        X_next     = zeros(D, N_fw);
        evals_next = cell(1, N_fw);
        f_next     = zeros(1, N_fw);

        X_next(:, 1)  = best_xi;
        evals_next{1} = best_eval;
        f_next(1)     = best_obj;

        num_pool = numel(f_all);
        c1 = randi(num_pool, 1, N_fw - 1);
        c2 = randi(num_pool, 1, N_fw - 1);
        pick = c1;
        mask_c2 = (f_all(c2) < f_all(c1));
        pick(mask_c2) = c2(mask_c2);

        for m = 1:(N_fw - 1)
            p_idx = pick(m);
            X_next(:, m + 1)  = X_all(:, p_idx);
            evals_next{m + 1} = evals_all{p_idx};
            f_next(m + 1)     = f_all(p_idx);
        end

        X_fw     = X_next;
        evals_fw = evals_next;
        f_fw     = f_next;

        % 更新历史记录
        history.best_obj_J(g + 1)     = best_eval.obj_J;
        history.best_fitness_F(g + 1) = best_eval.fitness_F;
        history.best_RRE(g + 1)       = best_eval.RRE;
        history.best_cond_num(g + 1)  = best_eval.cond_num;
        history.elapsed_sec(g + 1)    = toc(t_start);
        history.outer_evals(g + 1)    = tot_outer_evals;
        history.inner_evals(g + 1)    = tot_inner_evals;
    end

    % 3. 连续模式 (M2/M3) 选配极轻量单纯形局部微调（默认仅在 fwa_cfg.local_polish == true 时触发；
    %    消融实验中统一设为 false 以保持 M0~M3 100% 纯 EFWA 公平预算对标）
    if isfield(fwa_cfg, 'local_polish') && fwa_cfg.local_polish && ...
            (strcmp(lvl, 'M2') || strcmp(lvl, 'M3'))
        nm_opts = optimset('Display', 'off', 'MaxFunEvals', 80, 'TolX', 1e-3, 'TolFun', 1e-2);
        obj_fn  = @(z) eval_scalar_obj(z, prob);
        xi_pol  = fminsearch(obj_fn, best_xi, nm_opts);
        [ev_pol, xi_pol_rep] = vpees_varpro_eval(xi_pol, prob);
        if ev_pol.obj_J < best_eval.obj_J
            best_eval = ev_pol;
            best_xi   = xi_pol_rep;
        end
    end
end

function val = eval_scalar_obj(z, prob)
    if any(z < 0) || any(z > 1)
        out_pen = sum(max(0, -z).^2 + max(0, z - 1).^2);
        val = 1e30 * (1 + out_pen);
        return;
    end
    ev = vpees_varpro_eval(z, prob);
    val = ev.obj_J;
end

function X_init = build_initial_fireworks(prob, D, N_fw)
    % 第 1 个烟花采用沿艇体核心区 [-11.5, +11.5] m 均匀排布的物理先验种子（M0~M3 共用同一先验），
    % 其余烟花在 [0, 1]^D 中采用分层拉丁超立方/均匀随机采样保证全局覆盖
    X_init = rand(D, N_fw);
    N   = prob.num_loops;
    lvl = upper(prob.ablation_level);
    hcfg = prob.hull_cfg;

    % 构造各朝向组均匀轴向分布种子 xi_u0
    xi_u0 = 0.5 * ones(N, 1);
    for ax_id = 1:3
        idx = find(prob.axis_code == ax_id);
        K = numel(idx);
        if K == 1
            % 单个调节环默认置于围壳偏首区 (-4 m)
            u_seed = -4.0;
        elseif K > 1
            u_seed = linspace(-11.5, 11.5, K).';
        else
            continue;
        end
        xi_u0(idx) = (u_seed - hcfg.x_min) ./ (hcfg.x_max - hcfg.x_min);
    end

    if strcmp(lvl, 'M0') || strcmp(lvl, 'M1')
        X_init(:, 1) = min(max(xi_u0, 0), 1);
    elseif strcmp(lvl, 'M2')
        X_init(:, 1) = [min(max(xi_u0, 0), 1); 0.92 * ones(N, 1)];
    else % 'M3'
        % 计算对应 w = 0 的编码坐标 xi_w0，使种子 1 严格落在 M2 流形上
        u_s = hcfg.x_min + xi_u0 .* (hcfg.x_max - hcfg.x_min);
        [~, ~, w_min, w_max, ~] = vpees_submarine_envelope(u_s, zeros(N, 1), hcfg);
        xi_w0 = (0.0 - w_min) ./ max(w_max - w_min, 1e-6);
        xi_w0 = min(max(xi_w0, 0), 1);
        X_init(:, 1) = [min(max(xi_u0, 0), 1); 0.92 * ones(N, 1); xi_w0];

        if N_fw >= 2
            % 种子 2：赋予中前部围壳区圆环正向垂向偏置探索初值
            xi_w2 = xi_w0;
            sail_near = (u_s >= -8.0) & (u_s <= 2.0);
            xi_w2(sail_near) = 0.80;
            X_init(:, 2) = [min(max(xi_u0, 0), 1); 0.82 * ones(N, 1); xi_w2];
        end
    end
end
