function metrics = vpees_calc_metrics(B_calc, B_ref, A)
%VPEES_CALC_METRICS 统一三维三分量磁场误差指标与核矩阵奇异值/条件数评估
%
%   metrics = vpees_calc_metrics(B_calc, B_ref, A)
%
%   严格对齐《五人团队分工与Agent辅助开发指南.md》第 2.4 节公式（陈功轩 2026 式 15-17）：
%       - fitness_F : F = 1e16 * sum(||B_calc^(i) - B_ref^(i)||_2^2)
%       - rel_error : RRE 或 RE = ||B_calc - B_ref||_F / ||B_ref||_F (无量纲小数，乘 100 为百分比)
%       - rmse_nT   : 点均三维矢量均方根误差 (单位: nT)
%       - max_err_nT: 全平面最大单点矢量误差模值 (单位: nT)
%       - cond_num  : 核矩阵二范数条件数 sigma_max(A) / sigma_min(A)

    B_calc = double(B_calc);
    B_ref  = double(B_ref);

    if ~isequal(size(B_calc), size(B_ref))
        error('vpees_calc_metrics:DimMismatch', ...
            'B_calc (%dx%d) 与 B_ref (%dx%d) 维度不一致。', ...
            size(B_calc, 1), size(B_calc, 2), size(B_ref, 1), size(B_ref, 2));
    end

    diff_B = B_calc - B_ref;
    sq_err_sum = sum(diff_B(:) .^ 2);
    sq_ref_sum = sum(B_ref(:) .^ 2);

    metrics = struct();
    metrics.fitness_F  = 1e16 * sq_err_sum;
    metrics.rel_error  = sqrt(sq_err_sum) / max(sqrt(sq_ref_sum), realmin);
    metrics.rel_error_pct = 100 * metrics.rel_error;

    pt_err_norm_T = sqrt(sum(diff_B .^ 2, 2));
    metrics.rmse_nT    = 1e9 * sqrt(mean(pt_err_norm_T .^ 2));
    metrics.max_err_nT = 1e9 * max(pt_err_norm_T);

    if nargin >= 3 && ~isempty(A)
        s = svd(double(A), 'econ');
        metrics.singular_values = s;
        if isempty(s) || s(end) <= 0
            metrics.cond_num = Inf;
        else
            metrics.cond_num = s(1) / s(end);
        end
    else
        metrics.singular_values = [];
        metrics.cond_num = NaN;
    end
end
