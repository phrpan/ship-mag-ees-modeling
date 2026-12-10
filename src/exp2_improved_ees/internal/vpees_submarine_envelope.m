function [R_hull, Z_top, w_min, w_max, R_env, cfg] = vpees_submarine_envelope(u, w, cfg)
%VPEES_SUBMARINE_ENVELOPE 潜艇三维流线变半径包络 R_hull(x) 与指挥台围壳垂向偏置边界定义
%
%   cfg = vpees_submarine_envelope()
%   [R_hull, Z_top, w_min, w_max, R_env, cfg] = vpees_submarine_envelope(u, w, cfg)
%
%   数学模型定义（对齐 COMSOL 6.3 magnetic_signature_submarine 32 m 潜艇轮廓）：
%       1. 主艇体三段 C^1 连续 Myring 型变半径包络 R_hull(x) (x in [-16, +16] m)：
%          - 椭球钝首段 [-16.0, -10.0) m: R_tip + (R0 - R_tip)*(1 - ((x_bow - x)/L_bow)^2)^(1/2)
%          - 平行中体段 [-10.0,  +8.0] m: R0 = 2.5 m
%          - 流线锥尾段 ( +8.0, +16.0] m: R_tip + (R0 - R_tip)*(1 - ((x - x_stern)/L_stern)^1.8)
%       2. 指挥台围壳超高斯脊线上包络 Z_top(u)：
%          Z_top(u) = R_hull(u) + H_sail * exp(-((u - u_sail)/(L_sail/2))^4)
%       3. 圆心垂向偏置窗口 [w_min(u), w_max(u)] 与三维耦合截面半径上界 R_env(u, w)：
%          w_min(u) = max(w_box_min, -R_hull(u) + R_min)
%          w_max(u) = min(w_box_max,  Z_top(u)  - R_min)
%          R_env(u, w) = min([R_hull(u), Z_top(u) - w, R_hull(u) + w])
%          特殊性质：当 w == 0 时，R_env(u, 0) === R_hull(u)，保证 M2 严格是 M3 的嵌套子空间。

    default_cfg = struct( ...
        'L_total',   32.0, ...
        'x_min',    -16.0, ...
        'x_max',     16.0, ...
        'R0',         2.50, ...
        'R_tip',      0.45, ...
        'R_min',      0.40, ...
        'x_bow',    -10.0, ...
        'p_bow',      2.0, ...
        'x_stern',    8.0, ...
        'p_stern',    1.8, ...
        'u_sail',    -3.25, ...
        'L_sail',     5.50, ...
        'H_sail',     1.80, ...
        'b_sail',     0.85, ...
        'w_box_min', -1.00, ...
        'w_box_max',  2.50  ...
    );

    if nargin == 0
        R_hull = default_cfg;
        return;
    end

    if nargin < 3 || isempty(cfg)
        cfg = default_cfg;
    else
        fn = fieldnames(default_cfg);
        for k = 1:numel(fn)
            if ~isfield(cfg, fn{k}) || isempty(cfg.(fn{k}))
                cfg.(fn{k}) = default_cfg.(fn{k});
            end
        end
    end

    u = double(u);
    if nargin < 2 || isempty(w)
        w = zeros(size(u));
    else
        w = double(w);
        if isscalar(w) && ~isscalar(u)
            w = repmat(w, size(u));
        elseif isscalar(u) && ~isscalar(w)
            u = repmat(u, size(w));
        end
    end

    % 裁剪超出首尾顶点的坐标至艇体端点
    u_clamped = min(max(u, cfg.x_min), cfg.x_max);

    % 1. 三段式 Myring 主艇体半径包络 R_hull(u)
    R_hull = repmat(cfg.R0, size(u_clamped));

    L_bow = cfg.x_bow - cfg.x_min;
    mask_bow = (u_clamped < cfg.x_bow);
    if any(mask_bow(:))
        xi_bow = min(max((cfg.x_bow - u_clamped(mask_bow)) ./ L_bow, 0), 1);
        R_hull(mask_bow) = cfg.R_tip + (cfg.R0 - cfg.R_tip) .* ...
            (max(0, 1 - xi_bow .^ cfg.p_bow)) .^ (1 / cfg.p_bow);
    end

    L_stern = cfg.x_max - cfg.x_stern;
    mask_stern = (u_clamped > cfg.x_stern);
    if any(mask_stern(:))
        xi_stern = min(max((u_clamped(mask_stern) - cfg.x_stern) ./ L_stern, 0), 1);
        R_hull(mask_stern) = cfg.R_tip + (cfg.R0 - cfg.R_tip) .* ...
            max(0, 1 - xi_stern .^ cfg.p_stern);
    end

    % 2. 指挥台围壳超高斯脊线上包络 Z_top(u)
    sail_arg = (u_clamped - cfg.u_sail) ./ (cfg.L_sail / 2);
    Z_top = R_hull + cfg.H_sail .* exp(-(sail_arg .^ 4));

    % 3. 局部允许的圆心垂向偏置区间 [w_min(u), w_max(u)]
    w_min = max(cfg.w_box_min, -R_hull + cfg.R_min);
    w_max = min(cfg.w_box_max,  Z_top  - cfg.R_min);
    % 若首尾极尖端 w_min > w_max，收缩至中轴 0
    deg_mask = (w_min > w_max);
    if any(deg_mask(:))
        w_min(deg_mask) = 0;
        w_max(deg_mask) = 0;
    end

    % 4. 三维艇体+围壳耦合截面半径上界 R_env(u, w)
    R_env = min(R_hull, min(Z_top - w, R_hull + w));
    R_env = max(R_env, cfg.R_min);
end
