function fig_paths = plot_exp2_ablation_figures(ablation_summary, figs_dir)
%PLOT_EXP2_ABLATION_FIGURES 绘制改进型电性等效源 (VP-EES) 出版级双格式 (.pdf + .png) 消融对比图表集
%
%   fig_paths = plot_exp2_ablation_figures(ablation_summary, figs_dir)
%
%   严格遵守《五人团队分工与Agent辅助开发指南.md》第 4.2 节全文统一作图规范：
%       - 白色背景 ('Color', 'w')，全局字号 >= 11 pt，统一数学符号体系；
%       - 每张图同步输出矢量图 .pdf (无限放大不失真) 与 300 dpi 高清位图 .png。
%
%   输出 4 组核心学术图表：
%       1. fig1_vpees_3d_hull_and_coils      : 潜艇三维流线包络+围壳几何与 M0 vs M3 空间等效线圈对比
%       2. fig2_ablation_convergence_speedup : 四级消融收敛轨迹、百倍提速比与核矩阵奇异值良态谱
%       3. fig3_ablation_multidepth_accuracy : 三工况五平面 (含 z=+15m 上空非对称面) RE(%) 阶梯消融图
%       4. fig4_spatial_field_and_residuals  : 三维磁场模值+红色矢量锥重构图与统一色标上空残差热力图

    if ~isfolder(figs_dir)
        mkdir(figs_dir);
    end

    T      = ablation_summary.table;
    models = ablation_summary.models;      % 3 x 4 cell (case1..3 x M0..M3)
    planes = ablation_summary.case_planes; % 3 x 1 cell

    % 统一学术配色方案 (Nature / IEEE 沉稳高对比色系)
    colors_lvl = [ ...
        0.52, 0.56, 0.62; ...  % M0: 冷岩灰 (Baseline)
        0.22, 0.49, 0.72; ...  % M1: 钢青蓝 (VP Accel)
        0.90, 0.53, 0.13; ...  % M2: 琥珀橙 (Var-Radius Envelope)
        0.82, 0.16, 0.18  ...  % M3: 朱砂红 (Full VP-EES + Sail Offset)
    ];

    fig_paths = struct();

    %% ====================================================================
    %  图 1：潜艇三维变半径包络 + 指挥台围壳几何与 M0 vs M3 空间等效线圈分布
    %% ====================================================================
    fig1 = figure('Name', 'VP-EES 3D Hull & Coils', 'Color', 'w', ...
                  'Position', [60, 60, 1340, 840], 'Visible', 'off');
    tl1 = tiledlayout(fig1, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    % (a) case1 下 M0 基准模型三维线圈 (展示定半径 2.5m 在首尾刺出壳体且缺失围壳偏置)
    ax1a = nexttile(tl1, 1);
    draw_3d_submarine_and_coils(ax1a, models{1, 1}, ...
        '(a) M0 基准模型等效线圈 (case1: R \equiv 2.5 m, 锁死 z=0, 首尾越界)');

    % (b) case1 下 M3 完整版 VP-EES 三维线圈 (展示首尾收缩贴合与围壳垂向抬升)
    ax1b = nexttile(tl1, 2);
    draw_3d_submarine_and_coils(ax1b, models{1, 4}, ...
        '(b) M3 改进型 VP-EES 等效线圈 (case1: 首尾流线收缩 + 围壳 +Z 偏置)');

    % (c) 潜艇 XZ 纵剖面三维耦合包络边界与三工况 M3 线圈空间包络核验
    ax1c = nexttile(tl1, 3);
    draw_xz_envelope_verification(ax1c, {models{1, 4}, models{2, 4}, models{3, 4}});

    % (d) case3 三轴全分量斜交场 (3X + 2Y + 3Z) 三维正交载流圆环协同分布
    ax1d = nexttile(tl1, 4);
    draw_3d_submarine_and_coils(ax1d, models{3, 4}, ...
        '(d) M3 三轴全分量正交等效线圈阵列 (case3: 3X + 2Y + 3Z 协同重构)');

    fig_paths.fig1 = export_dual_format(fig1, figs_dir, 'fig1_vpees_3d_hull_and_coils');
    close(fig1);

    %% ====================================================================
    %  图 2：四级消融收敛轨迹、计算耗时百倍加速比与奇异值良态衰减谱
    %% ====================================================================
    fig2 = figure('Name', 'Ablation Convergence & Speedup', 'Color', 'w', ...
                  'Position', [80, 100, 1440, 460], 'Visible', 'off');
    tl2 = tiledlayout(fig2, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

    % (a) case1 适应度 F 随真实物理耗时收敛曲线 (双对数轴直观展示百倍左移提速)
    ax2a = nexttile(tl2, 1);
    hold(ax2a, 'on');
    lvl_labels = {'M0 (原论文内层EFWA)', 'M1 (仅VP闭式加速)', 'M2 (VP+连续变半径)', 'M3 (完整VP-EES)'};
    line_styles = {'--', '-.', '-', '-'};
    mk_list = {'o', 's', '^', 'd'};
    for il = 1:4
        h_it = models{1, il}.iter_history;
        t_vec = max(h_it.elapsed_sec, 1e-3);
        f_vec = max(h_it.best_fitness_F, 1e-3);
        mk_idx = round(linspace(1, numel(t_vec), 8));
        plot(ax2a, t_vec, f_vec, 'LineStyle', line_styles{il}, 'Color', colors_lvl(il, :), ...
             'LineWidth', 2.0, 'Marker', mk_list{il}, 'MarkerIndices', mk_idx, ...
             'MarkerSize', 5.5, 'MarkerFaceColor', colors_lvl(il, :), ...
             'DisplayName', lvl_labels{il});
    end
    set(ax2a, 'XScale', 'log', 'YScale', 'log', 'FontSize', 11, 'LineWidth', 1.0, 'Box', 'on');
    grid(ax2a, 'on');
    xlabel(ax2a, '真实求解耗时 t (s, 对数坐标)', 'FontSize', 11.5, 'FontWeight', 'bold');
    ylabel(ax2a, '目标适应度 F (\alpha = 10^{16})', 'FontSize', 11.5, 'FontWeight', 'bold');
    title(ax2a, '(a) 变投影百倍加速与残差收敛轨迹 (case1)', 'FontSize', 12, 'FontWeight', 'bold');
    legend(ax2a, 'Location', 'southwest', 'FontSize', 9.5, 'Box', 'on');

    % (b) 三工况四级模型训练耗时 (对数柱状图) 与加速比标注
    ax2b = nexttile(tl2, 2);
    rt_mat = reshape(T.runtime_sec, 4, 3).';       % 3 x 4 (cases x levels)
    sp_mat = reshape(T.speedup_vs_M0, 4, 3).';     % 3 x 4
    bh2 = bar(ax2b, rt_mat, 'grouped', 'BarWidth', 0.82);
    for il = 1:4
        bh2(il).FaceColor = colors_lvl(il, :);
        bh2(il).EdgeColor = 'none';
    end
    set(ax2b, 'YScale', 'log', 'XTickLabel', {'case1 (5环)', 'case2 (7环)', 'case3 (8环)'}, ...
        'FontSize', 11, 'LineWidth', 1.0, 'Box', 'on');
    ylim(ax2b, [0.1, max(rt_mat(:)) * 4.5]);
    grid(ax2b, 'on');
    ylabel(ax2b, '总反演耗时 (s, 对数坐标)', 'FontSize', 11.5, 'FontWeight', 'bold');
    title(ax2b, '(b) 三工况求解耗时与相对 M0 加速比', 'FontSize', 12, 'FontWeight', 'bold');
    % 在 M1 与 M3 柱顶标注加速倍数
    for il = [2, 4]
        xt = bh2(il).XEndPoints;
        yt = bh2(il).YEndPoints;
        for ic = 1:3
            text(ax2b, xt(ic), yt(ic) * 1.28, sprintf('%.0fx', sp_mat(ic, il)), ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                'FontSize', 9.0, 'FontWeight', 'bold', 'Color', colors_lvl(il, :));
        end
    end
    legend(ax2b, {'M0', 'M1', 'M2', 'M3'}, 'Location', 'northeast', ...
           'Orientation', 'horizontal', 'FontSize', 9.5);

    % (c) 核矩阵归一化奇异值衰减谱 sigma_k / sigma_1 与良态条件数阈值验证 (case3, N=8)
    ax2c = nexttile(tl2, 3);
    hold(ax2c, 'on');
    for il = 1:4
        sv = models{3, il}.singular_values;
        sv_norm = sv ./ sv(1);
        leg_str = sprintf('%s (\\kappa_2=%.1f)', levels_short(il), models{3, il}.cond_num);
        plot(ax2c, 1:numel(sv_norm), sv_norm, '-o', 'Color', colors_lvl(il, :), ...
             'LineWidth', 2.0, 'MarkerSize', 6, 'MarkerFaceColor', colors_lvl(il, :), ...
             'DisplayName', leg_str);
    end
    yline(ax2c, 1 / 50, '--k', '软惩罚免罚下界 1/\kappa_{th} (\kappa_{th}=50)', ...
          'LineWidth', 1.3, 'FontSize', 9.5, 'LabelHorizontalAlignment', 'left', ...
          'HandleVisibility', 'off');
    set(ax2c, 'YScale', 'log', 'XTick', 1:8, 'FontSize', 11, 'LineWidth', 1.0, 'Box', 'on');
    ylim(ax2c, [5e-3, 1.4]);
    xlim(ax2c, [0.7, 8.3]);
    grid(ax2c, 'on');
    xlabel(ax2c, '奇异值序号 k', 'FontSize', 11.5, 'FontWeight', 'bold');
    ylabel(ax2c, '归一化奇异值 \sigma_k / \sigma_1', 'FontSize', 11.5, 'FontWeight', 'bold');
    title(ax2c, '(c) 核矩阵 A(\theta) 奇异值良态谱 (case3, N=8)', 'FontSize', 12, 'FontWeight', 'bold');
    legend(ax2c, 'Location', 'southwest', 'FontSize', 9.5);

    fig_paths.fig2 = export_dual_format(fig2, figs_dir, 'fig2_ablation_convergence_and_speedup');
    close(fig2);

    %% ====================================================================
    %  图 3：三工况五平面 (建模面 + 远近水下面 + 上方航空磁探面) 四级消融精度跃升图
    %% ====================================================================
    fig3 = figure('Name', 'Ablation Multi-Depth Accuracy', 'Color', 'w', ...
                  'Position', [60, 60, 1380, 840], 'Visible', 'off');
    tl3 = tiledlayout(fig3, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    case_titles = { ...
        '(a) case1 (极地垂直场) 五平面相对误差 RE (%)', ...
        '(b) case2 (低纬斜交场) 五平面相对误差 RE (%)', ...
        '(c) case3 (三轴斜交场) 五平面相对误差 RE (%)' ...
    };
    plane_labels = {'z=-15m(训)', 'z=-10m(近)', 'z=-20m(远)', 'z=-30m(深)', 'z=+15m(上空)'};

    uw_means = zeros(4, 3);    % 水下 4 平面平均 RE: 4 levels x 3 cases
    air_means = zeros(4, 3);   % 上空 z=+15m RE:     4 levels x 3 cases

    for ic = 1:3
        ax3 = nexttile(tl3, ic);
        rows_c = ((ic - 1) * 4 + 1):(ic * 4);
        % 5 planes x 4 levels 矩阵供 grouped bar 按平面分组展示 M0->M3 阶梯下降
        re_c = [ ...
            T.train_RE_z_minus15_pct(rows_c), ...
            T.extrap_RE_z_minus10_pct(rows_c), ...
            T.extrap_RE_z_minus20_pct(rows_c), ...
            T.extrap_RE_z_minus30_pct(rows_c), ...
            T.extrap_RE_z_plus15_pct(rows_c) ...
        ].'; % 5 x 4

        uw_means(:, ic)  = mean(re_c(1:4, :), 1).';
        air_means(:, ic) = re_c(5, :).';

        bh3 = bar(ax3, re_c, 'grouped', 'BarWidth', 0.84);
        for il = 1:4
            bh3(il).FaceColor = colors_lvl(il, :);
            bh3(il).EdgeColor = 'none';
        end
        % 采用对数纵轴清晰兼顾 0.05% 水下高精度区与 35% 上空非对称外推区
        set(ax3, 'YScale', 'log', 'XTickLabel', plane_labels, ...
            'FontSize', 10.5, 'LineWidth', 1.0, 'Box', 'on');
        ylim(ax3, [0.035, 80]);
        yline(ax3, 5.0, '--', '原论文 5% 建模基准线', 'Color', [0.3, 0.3, 0.3], ...
              'LineWidth', 1.1, 'FontSize', 9.0, 'LabelHorizontalAlignment', 'center', ...
              'HandleVisibility', 'off');
        grid(ax3, 'on');
        ylabel(ax3, '相对误差 RE (%, 对数坐标)', 'FontSize', 11, 'FontWeight', 'bold');
        title(ax3, case_titles{ic}, 'FontSize', 12, 'FontWeight', 'bold');
        if ic == 1
            legend(ax3, {'M0 (基准)', 'M1 (+VP)', 'M2 (+变半径)', 'M3 (+围壳偏置)'}, ...
                   'Location', 'northwest', 'FontSize', 9.2);
        end

        % 标注 M3 在各平面的精确百分比数值
        xt3 = bh3(4).XEndPoints;
        yt3 = bh3(4).YEndPoints;
        for ip = 1:5
            text(ax3, xt3(ip), yt3(ip) * 1.16, sprintf('%.2f%%', re_c(ip, 4)), ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                'FontSize', 8.2, 'FontWeight', 'bold', 'Color', colors_lvl(4, :));
        end
    end

    % (d) 三工况综合平均消融增益曲线：水下四平面平均 RE vs 上空 z=+15m 非对称外推 RE
    ax3d = nexttile(tl3, 4);
    avg_uw  = mean(uw_means, 2);   % 4 x 1
    avg_air = mean(air_means, 2);  % 4 x 1

    yyaxis(ax3d, 'left');
    p_uw = plot(ax3d, 1:4, avg_uw, '-s', 'Color', [0.12, 0.42, 0.72], ...
                'LineWidth', 2.4, 'MarkerSize', 8, 'MarkerFaceColor', [0.12, 0.42, 0.72]);
    ylabel(ax3d, '水下四平面平均 RE (%)', 'FontSize', 11.5, 'FontWeight', 'bold');
    ylim(ax3d, [0, max(avg_uw) * 1.30]);
    ax3d.YColor = [0.12, 0.42, 0.72];
    for il = 1:4
        if il == 4
            y_off = -max(avg_uw) * 0.08;
        else
            y_off = max(avg_uw) * 0.05;
        end
        text(ax3d, il, avg_uw(il) + y_off, sprintf('%.2f%%', avg_uw(il)), ...
            'HorizontalAlignment', 'center', 'FontSize', 9.5, ...
            'FontWeight', 'bold', 'Color', [0.12, 0.42, 0.72]);
    end

    yyaxis(ax3d, 'right');
    p_air = plot(ax3d, 1:4, avg_air, '-d', 'Color', [0.82, 0.16, 0.18], ...
                 'LineWidth', 2.4, 'MarkerSize', 8, 'MarkerFaceColor', [0.82, 0.16, 0.18]);
    ylabel(ax3d, '艇体上方 z=+15m 非对称外推 RE (%)', 'FontSize', 11.5, 'FontWeight', 'bold');
    ylim(ax3d, [0, max(avg_air) * 1.28]);
    ax3d.YColor = [0.82, 0.16, 0.18];
    for il = 1:4
        if il == 1
            y_off_r = -max(avg_air) * 0.07;
        else
            y_off_r = max(avg_air) * 0.05;
        end
        text(ax3d, il, avg_air(il) + y_off_r, sprintf('%.2f%%', avg_air(il)), ...
            'HorizontalAlignment', 'center', 'FontSize', 9.5, ...
            'FontWeight', 'bold', 'Color', [0.82, 0.16, 0.18]);
    end

    set(ax3d, 'XTick', 1:4, 'XTickLabel', {'M0 (基准)', 'M1 (+VP消元)', 'M2 (+流线变半径)', 'M3 (+围壳垂向偏置)'}, ...
        'FontSize', 10.5, 'LineWidth', 1.0, 'Box', 'on');
    xlim(ax3d, [0.7, 4.3]);
    grid(ax3d, 'on');
    title(ax3d, '(d) 三工况平均消融阶梯增益：水下重构 vs 上空非对称外推', 'FontSize', 12, 'FontWeight', 'bold');
    legend(ax3d, [p_uw, p_air], {'水下平面平均 RE (M1\rightarrowM2 主导跃升)', ...
           '上空 z=+15m 外推 RE (M2\rightarrowM3 围壳偏置突破)'}, ...
           'Location', 'northeast', 'FontSize', 9.2);

    fig_paths.fig3 = export_dual_format(fig3, figs_dir, 'fig3_ablation_multidepth_accuracy');
    close(fig3);

    %% ====================================================================
    %  图 4：三维平面模值+红色矢量箭头重构图 & 上空 z=+15m 统一色标空间残差对比图
    %% ====================================================================
    fig4 = figure('Name', 'Spatial Vector Field & Unified Residual Maps', 'Color', 'w', ...
                  'Position', [50, 50, 1460, 860], 'Visible', 'off');
    tl4 = tiledlayout(fig4, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

    % 选取最具代表性的 case1 (垂直地磁下围壳畸变与重构特征极其鲜明)
    pts_m15 = planes{1}(1).pts_xyz;
    B_tr_m15 = planes{1}(1).B_true;
    B_m0_m15 = predict_improved_vpees(models{1, 1}, pts_m15);
    B_m3_m15 = predict_improved_vpees(models{1, 4}, pts_m15);

    cmax_m15_uT = 1e6 * max(vecnorm(B_tr_m15, 2, 2));

    % (a) z=-15m 真值三维磁场矢量分布图 (模值伪彩面 + 红色三维矢量箭头，对标原论文图4)
    ax4a = nexttile(tl4, 1);
    draw_3d_plane_vector_field(ax4a, pts_m15, B_tr_m15, cmax_m15_uT, ...
        '(a) z=-15m 潜艇扰动场真值 B_{true}');

    % (b) z=-15m M3 (VP-EES) 重构三维磁场矢量分布图
    ax4b = nexttile(tl4, 2);
    met_m3_tr = vpees_calc_metrics(B_m3_m15, B_tr_m15);
    draw_3d_plane_vector_field(ax4b, pts_m15, B_m3_m15, cmax_m15_uT, ...
        sprintf('(b) z=-15m VP-EES (M3) 重构场 (RE=%.2f%%)', met_m3_tr.rel_error_pct));

    % (c) 龙骨正下方纵向测线 (y = 0, z = -15 m) 三分量逐点波形对比
    ax4c = nexttile(tl4, 3);
    keel_mask = (abs(pts_m15(:, 2)) < 1e-6);
    [xk, ord_k] = sort(pts_m15(keel_mask, 1));
    Bt_k = 1e9 .* B_tr_m15(keel_mask, :); Bt_k = Bt_k(ord_k, :);
    B0_k = 1e9 .* B_m0_m15(keel_mask, :); B0_k = B0_k(ord_k, :);
    B3_k = 1e9 .* B_m3_m15(keel_mask, :); B3_k = B3_k(ord_k, :);

    hold(ax4c, 'on');
    plot(ax4c, xk, Bt_k(:, 3), 'k-',  'LineWidth', 2.2, 'DisplayName', 'B_z 真值');
    plot(ax4c, xk, B0_k(:, 3), '--',  'Color', colors_lvl(1, :), 'LineWidth', 1.7, 'DisplayName', 'B_z (M0 基准)');
    plot(ax4c, xk, B3_k(:, 3), 'r:',  'LineWidth', 2.2, 'DisplayName', 'B_z (M3 VP-EES)');
    plot(ax4c, xk, Bt_k(:, 1), '-',   'Color', [0.15, 0.45, 0.75], 'LineWidth', 1.8, 'DisplayName', 'B_x 真值');
    plot(ax4c, xk, B3_k(:, 1), 'o',   'Color', [0.90, 0.45, 0.10], 'MarkerSize', 4.2, 'LineWidth', 1.2, 'DisplayName', 'B_x (M3 VP-EES)');
    set(ax4c, 'FontSize', 10.5, 'LineWidth', 1.0, 'Box', 'on');
    xlim(ax4c, [-40, 40]);
    ylim(ax4c, [-2600, 950]);
    grid(ax4c, 'on');
    xlabel(ax4c, '纵向坐标 x (m)', 'FontSize', 11, 'FontWeight', 'bold');
    ylabel(ax4c, '磁感应强度分量 (nT)', 'FontSize', 11, 'FontWeight', 'bold');
    title(ax4c, '(c) 龙骨中线 (y=0, z=-15m) 分量重构对比', 'FontSize', 11.5, 'FontWeight', 'bold');
    legend(ax4c, 'Location', 'southeast', 'FontSize', 8.8, 'NumColumns', 2);

    % (d)-(f) z=+15m 上方航空磁探面 M0 vs M2 vs M3 空间残差热力图（严格统一 Colorbar！）
    pts_p15  = planes{1}(5).pts_xyz;
    B_tr_p15 = planes{1}(5).B_true;
    B_m0_p15 = predict_improved_vpees(models{1, 1}, pts_p15);
    B_m2_p15 = predict_improved_vpees(models{1, 3}, pts_p15);
    B_m3_p15 = predict_improved_vpees(models{1, 4}, pts_p15);

    err_m0_nT = 1e9 .* vecnorm(B_m0_p15 - B_tr_p15, 2, 2);
    err_m2_nT = 1e9 .* vecnorm(B_m2_p15 - B_tr_p15, 2, 2);
    err_m3_nT = 1e9 .* vecnorm(B_m3_p15 - B_tr_p15, 2, 2);
    common_clim_nT = [0, max([err_m0_nT; err_m2_nT; err_m3_nT])];

    re0_p15 = vpees_calc_metrics(B_m0_p15, B_tr_p15).rel_error_pct;
    re2_p15 = vpees_calc_metrics(B_m2_p15, B_tr_p15).rel_error_pct;
    re3_p15 = vpees_calc_metrics(B_m3_p15, B_tr_p15).rel_error_pct;

    ax4d = nexttile(tl4, 4);
    draw_residual_heatmap(ax4d, pts_p15, err_m0_nT, common_clim_nT, ...
        sprintf('(d) z=+15m 上空残差: M0 基准 (RE=%.2f%%)', re0_p15), false);

    ax4e = nexttile(tl4, 5);
    draw_residual_heatmap(ax4e, pts_p15, err_m2_nT, common_clim_nT, ...
        sprintf('(e) z=+15m 上空残差: M2 无偏置 (RE=%.2f%%)', re2_p15), false);

    ax4f = nexttile(tl4, 6);
    draw_residual_heatmap(ax4f, pts_p15, err_m3_nT, common_clim_nT, ...
        sprintf('(f) z=+15m 上空残差: M3 围壳偏置 (RE=%.2f%%)', re3_p15), true);

    fig_paths.fig4 = export_dual_format(fig4, figs_dir, 'fig4_spatial_field_and_residual_maps');
    close(fig4);

    fprintf('\n[Figures] 4 组出版级高清双格式 (.pdf + 300dpi .png) 消融对比图已生成至：\n');
    fprintf('          %s\n', figs_dir);
end

%% ========================================================================
%  绘图子程序 1：三维透明潜艇+指挥台围壳网格与彩色空间等效载流圆环
%% ========================================================================
function draw_3d_submarine_and_coils(ax, model, title_str)
    hold(ax, 'on');
    hcfg = vpees_submarine_envelope();

    % 1. 绘制半透明主艇体曲面
    u_vec = linspace(hcfg.x_min, hcfg.x_max, 90);
    phi_vec = linspace(0, 2*pi, 40);
    [UU, PP] = meshgrid(u_vec, phi_vec);
    [R_u, ~, ~, ~, ~] = vpees_submarine_envelope(UU, zeros(size(UU)), hcfg);
    YY = R_u .* cos(PP);
    ZZ = R_u .* sin(PP);
    surf(ax, UU, YY, ZZ, 'FaceColor', [0.68, 0.76, 0.84], 'FaceAlpha', 0.22, ...
         'EdgeColor', [0.55, 0.63, 0.72], 'EdgeAlpha', 0.18, 'HandleVisibility', 'off');

    % 2. 绘制半透明背部指挥台围壳椭圆柱 + 顶盖
    th_s = linspace(0, 2*pi, 36);
    z_s  = linspace(2.15, hcfg.R0 + hcfg.H_sail, 10);
    [TT_s, ZZ_s] = meshgrid(th_s, z_s);
    XX_s = hcfg.u_sail + (hcfg.L_sail / 2) .* cos(TT_s);
    YY_s = hcfg.b_sail .* sin(TT_s);
    surf(ax, XX_s, YY_s, ZZ_s, 'FaceColor', [0.52, 0.64, 0.76], 'FaceAlpha', 0.30, ...
         'EdgeColor', 'none', 'HandleVisibility', 'off');
    patch(ax, hcfg.u_sail + (hcfg.L_sail/2).*cos(th_s), hcfg.b_sail.*sin(th_s), ...
          repmat(hcfg.R0 + hcfg.H_sail, size(th_s)), [0.52, 0.64, 0.76], ...
          'FaceAlpha', 0.35, 'EdgeColor', [0.40, 0.50, 0.62], 'HandleVisibility', 'off');

    % 3. 绘制各轴向等效通电圆环与电流方向切向箭头
    prm = model.params;
    N   = prm.num_loops;
    th_c = linspace(0, 2*pi, 100);
    ax_colors = [ ...
        0.12, 0.38, 0.82; ... % X 环：皇家蓝
        0.10, 0.62, 0.34; ... % Y 环：翡翠绿
        0.84, 0.16, 0.18  ... % Z 环：朱砂红
    ];
    ax_names = {'X向圆环', 'Y向圆环', 'Z向圆环'};
    plotted_ax = false(1, 3);

    for j = 1:N
        c0 = prm.center_xyz(j, :);
        Rj = prm.radius_m(j);
        Ij = prm.current_A(j);
        ach = upper(prm.axis_type(j));

        if ach == 'X'
            k_ax = 1;
            cx = repmat(c0(1), size(th_c));
            cy = c0(2) + Rj .* cos(th_c);
            cz = c0(3) + Rj .* sin(th_c);
            % theta = pi/4 处右手螺旋切向单位矢量
            sgn = sign(Ij); if sgn == 0, sgn = 1; end
            p_arr = [c0(1), c0(2) + Rj*cos(pi/4), c0(3) + Rj*sin(pi/4)];
            t_arr = sgn .* [0, -sin(pi/4), cos(pi/4)];
        elseif ach == 'Y'
            k_ax = 2;
            cx = c0(1) + Rj .* sin(th_c);
            cy = repmat(c0(2), size(th_c));
            cz = c0(3) + Rj .* cos(th_c);
            sgn = sign(Ij); if sgn == 0, sgn = 1; end
            p_arr = [c0(1) + Rj*sin(pi/4), c0(2), c0(3) + Rj*cos(pi/4)];
            t_arr = sgn .* [cos(pi/4), 0, -sin(pi/4)];
        else
            k_ax = 3;
            cx = c0(1) + Rj .* cos(th_c);
            cy = c0(2) + Rj .* sin(th_c);
            cz = repmat(c0(3), size(th_c));
            sgn = sign(Ij); if sgn == 0, sgn = 1; end
            p_arr = [c0(1) + Rj*cos(pi/4), c0(2) + Rj*sin(pi/4), c0(3)];
            t_arr = sgn .* [-sin(pi/4), cos(pi/4), 0];
        end

        lw = 1.8 + 1.4 * (abs(Ij) / max(max(abs(prm.current_A)), 1));
        if ~plotted_ax(k_ax)
            plot3(ax, cx, cy, cz, 'Color', ax_colors(k_ax, :), 'LineWidth', lw, ...
                  'DisplayName', ax_names{k_ax});
            plotted_ax(k_ax) = true;
        else
            plot3(ax, cx, cy, cz, 'Color', ax_colors(k_ax, :), 'LineWidth', lw, ...
                  'HandleVisibility', 'off');
        end
        plot3(ax, c0(1), c0(2), c0(3), 'o', 'Color', ax_colors(k_ax, :), ...
              'MarkerFaceColor', ax_colors(k_ax, :), 'MarkerSize', 4.5, 'HandleVisibility', 'off');
        quiver3(ax, p_arr(1), p_arr(2), p_arr(3), ...
                1.1*t_arr(1), 1.1*t_arr(2), 1.1*t_arr(3), 0, ...
                'Color', ax_colors(k_ax, :), 'LineWidth', 1.6, 'MaxHeadSize', 1.8, ...
                'HandleVisibility', 'off');
    end

    axis(ax, 'equal');
    xlim(ax, [-17.5, 17.5]);
    ylim(ax, [-4.2, 4.2]);
    zlim(ax, [-3.4, 5.0]);
    view(ax, [-28, 22]);
    grid(ax, 'on');
    set(ax, 'FontSize', 10.5, 'Box', 'on');
    xlabel(ax, 'x (m)', 'FontSize', 10.5, 'FontWeight', 'bold');
    ylabel(ax, 'y (m)', 'FontSize', 10.5, 'FontWeight', 'bold');
    zlabel(ax, 'z (m)', 'FontSize', 10.5, 'FontWeight', 'bold');
    title(ax, title_str, 'FontSize', 11.5, 'FontWeight', 'bold');
    legend(ax, 'Location', 'northeast', 'FontSize', 9.0);
end

%% ========================================================================
%  绘图子程序 2：潜艇 XZ 纵剖面三维包络边界与三工况 M3 线圈几何合规核验图
%% ========================================================================
function draw_xz_envelope_verification(ax, m3_list)
    hold(ax, 'on');
    u_dense = linspace(-16, 16, 400);
    [R_h, Z_top, w_min, w_max, ~] = vpees_submarine_envelope(u_dense, zeros(size(u_dense)));

    % 填充潜艇主壳 + 指挥台围壳纵剖面轮廓
    fill(ax, [u_dense, fliplr(u_dense)], [Z_top, fliplr(-R_h)], [0.85, 0.90, 0.95], ...
         'EdgeColor', [0.25, 0.35, 0.48], 'LineWidth', 1.8, 'DisplayName', '艇体+围壳物理边界');
    plot(ax, u_dense, R_h, ':', 'Color', [0.35, 0.45, 0.58], 'LineWidth', 1.2, 'HandleVisibility', 'off');
    plot(ax, u_dense, w_max, '--', 'Color', [0.80, 0.35, 0.10], 'LineWidth', 1.3, ...
         'DisplayName', '圆心垂向偏置上/下界 [w_{min}, w_{max}]');
    plot(ax, u_dense, w_min, '--', 'Color', [0.80, 0.35, 0.10], 'LineWidth', 1.3, 'HandleVisibility', 'off');

    c_cases = [0.82, 0.16, 0.18; 0.14, 0.48, 0.76; 0.12, 0.62, 0.34];
    mk_cases = {'o', 's', '^'};
    lbl_cases = {'case1 M3 圆心与包络半径', 'case2 M3 圆心与包络半径', 'case3 M3 圆心与包络半径'};

    for ic = 1:3
        prm = m3_list{ic}.params;
        u_c = prm.center_xyz(:, 1);
        w_c = prm.center_xyz(:, 3);
        R_c = prm.radius_m(:);
        % 画出圆心位置及 [w_j - R_j, w_j + R_j] 包络跨度误差棒（直观展示全部落在轮廓内）
        errorbar(ax, u_c, w_c, R_c, R_c, mk_cases{ic}, 'Color', c_cases(ic, :), ...
                 'MarkerFaceColor', c_cases(ic, :), 'MarkerSize', 5.8, ...
                 'LineWidth', 1.3, 'CapSize', 5, 'DisplayName', lbl_cases{ic});
    end

    xlim(ax, [-17.2, 17.2]);
    ylim(ax, [-3.5, 5.2]);
    grid(ax, 'on');
    set(ax, 'FontSize', 10.5, 'LineWidth', 1.0, 'Box', 'on');
    xlabel(ax, '纵向轴线坐标 u (m)', 'FontSize', 11, 'FontWeight', 'bold');
    ylabel(ax, '垂向坐标 z (m)', 'FontSize', 11, 'FontWeight', 'bold');
    title(ax, '(c) 潜艇 XZ 纵剖面三维耦合包络与三工况 M3 线圈几何包含核验', 'FontSize', 11.5, 'FontWeight', 'bold');
    legend(ax, 'Location', 'northwest', 'FontSize', 8.6, 'NumColumns', 2);
end

%% ========================================================================
%  绘图子程序 3：三维平面磁场模值伪彩切面 + 红色三维磁场矢量箭头 (对标原论文图 4/6)
%% ========================================================================
function draw_3d_plane_vector_field(ax, pts, B_mat, cmax_uT, title_str)
    hold(ax, 'on');
    xg = unique(pts(:, 1));
    yg = unique(pts(:, 2));
    nx = numel(xg);
    ny = numel(yg);

    X2 = reshape(pts(:, 1), ny, nx);
    Y2 = reshape(pts(:, 2), ny, nx);
    Z2 = zeros(ny, nx);

    B_uT = 1e6 .* B_mat;
    Bmag = reshape(vecnorm(B_uT, 2, 2), ny, nx);

    surf(ax, X2, Y2, Z2, Bmag, 'EdgeColor', [0.65, 0.65, 0.65], 'EdgeAlpha', 0.25, 'FaceColor', 'flat');
    colormap(ax, parula);
    clim(ax, [0, cmax_uT]);
    cb = colorbar(ax);
    cb.Label.String = '|B| (\muT)';
    cb.FontSize = 9.5;

    % 稀疏采样每 2 步 (4m 间距) 绘制红色三维磁场方向与幅值矢量箭头
    step_q = 2;
    Xq = X2(1:step_q:end, 1:step_q:end);
    Yq = Y2(1:step_q:end, 1:step_q:end);
    Zq = Z2(1:step_q:end, 1:step_q:end);
    Bx2 = reshape(B_uT(:, 1), ny, nx);
    By2 = reshape(B_uT(:, 2), ny, nx);
    Bz2 = reshape(B_uT(:, 3), ny, nx);

    scale_v = 11.0 / max(cmax_uT, 1e-6);
    quiver3(ax, Xq, Yq, Zq, ...
             scale_v .* Bx2(1:step_q:end, 1:step_q:end), ...
             scale_v .* By2(1:step_q:end, 1:step_q:end), ...
             scale_v .* Bz2(1:step_q:end, 1:step_q:end), 0, ...
            'Color', [0.86, 0.12, 0.12], 'LineWidth', 1.0, 'MaxHeadSize', 0.45);

    view(ax, [-36, 26]);
    xlim(ax, [-40, 40]);
    ylim(ax, [-40, 40]);
    zlim(ax, [-13, 6]);
    grid(ax, 'on');
    set(ax, 'FontSize', 10.0, 'Box', 'on');
    xlabel(ax, 'X (m)', 'FontSize', 10.5, 'FontWeight', 'bold');
    ylabel(ax, 'Y (m)', 'FontSize', 10.5, 'FontWeight', 'bold');
    zlabel(ax, '矢量幅值标尺', 'FontSize', 9.5);
    title(ax, title_str, 'FontSize', 11.2, 'FontWeight', 'bold');
end

%% ========================================================================
%  绘图子程序 4：统一色标空间残差二维热力图（叠加潜艇与指挥台围壳水平投影轮廓）
%% ========================================================================
function draw_residual_heatmap(ax, pts, err_nT, clim_vec, title_str, show_cb)
    xg = unique(pts(:, 1));
    yg = unique(pts(:, 2));
    nx = numel(xg);
    ny = numel(yg);
    E2 = reshape(err_nT, ny, nx);

    imagesc(ax, xg, yg, E2);
    set(ax, 'YDir', 'normal', 'FontSize', 10.5, 'LineWidth', 1.0, 'Box', 'on');
    colormap(ax, turbo);
    clim(ax, clim_vec);
    hold(ax, 'on');

    % 叠加潜艇主壳与指挥台围壳俯视轮廓虚线，直观定位围壳残差峰值
    hcfg = vpees_submarine_envelope();
    u_p = linspace(hcfg.x_min, hcfg.x_max, 150);
    R_p = vpees_submarine_envelope(u_p, zeros(size(u_p)), hcfg);
    plot(ax, [u_p, fliplr(u_p)], [R_p, -fliplr(R_p)], 'w--', 'LineWidth', 1.4);

    th_s = linspace(0, 2*pi, 80);
    plot(ax, hcfg.u_sail + (hcfg.L_sail/2)*cos(th_s), hcfg.b_sail*sin(th_s), ...
         'w-', 'LineWidth', 1.6);

    axis(ax, 'equal', 'tight');
    xlim(ax, [-40, 40]);
    ylim(ax, [-40, 40]);
    xlabel(ax, 'x (m)', 'FontSize', 10.5, 'FontWeight', 'bold');
    ylabel(ax, 'y (m)', 'FontSize', 10.5, 'FontWeight', 'bold');
    title(ax, title_str, 'FontSize', 11.2, 'FontWeight', 'bold');

    if show_cb
        cb = colorbar(ax);
        cb.Label.String = '矢量残差 ||\Delta B||_2 (nT, 三图统一色标)';
        cb.FontSize = 9.5;
    end
end

function s = levels_short(il)
    arr = {'M0', 'M1', 'M2', 'M3'};
    s = arr{il};
end

function out = export_dual_format(fig, figs_dir, base_name)
    pdf_path = fullfile(figs_dir, [base_name, '.pdf']);
    png_path = fullfile(figs_dir, [base_name, '.png']);
    exportgraphics(fig, pdf_path, 'ContentType', 'vector', 'BackgroundColor', 'white');
    exportgraphics(fig, png_path, 'Resolution', 300, 'BackgroundColor', 'white');
    out = struct('pdf', pdf_path, 'png', png_path);
end
