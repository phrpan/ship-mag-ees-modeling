function [moments, diagnostic] = solve_magnetic_system(F, field, solver, lambda)
%SOLVE_MAGNETIC_SYSTEM 截断数值零奇异值的 OLS 和零阶 Tikhonov。
% 用原始 SI 单位的核矩阵计算谱和条件数，避免形成正规方程。

[U,S,V] = svd(F, 'econ');
s = diag(S);
numeric_rank = nnz(s > max(size(F))*eps(s(1)));
condition = Inf;
if numeric_rank == size(F,2)
    condition = s(1)/s(end);
end
c = U.'*field;
active = 1:numeric_rank;
curve = struct();
switch solver
    case 'ols'
        moments = V(:,active) * (c(active) ./ s(active));
        lambda = 0;
    case 'tikhonov'
        if isempty(lambda)
            orthogonal_residual = norm(field - U*c);
            [lambda, curve] = choose_lambda(s, c, orthogonal_residual, size(F,1));
        end
        % lambda 与奇异值同单位。求解 ||F*m-B||^2 + lambda^2*||m||^2。
        filter = (s ./ hypot(s,lambda)) ./ hypot(s,lambda);
        moments = V(:,1:numel(s)) * (filter .* c);
end
diagnostic = struct('singular_values',s, 'cond_num',condition, ...
    'rank',numeric_rank, 'lambda',lambda, 'l_curve',curve, ...
    'train_RE',magnetic_relative_error(F*moments,field));
end

function [lambda, curve] = choose_lambda(s, c, orthogonal_residual, m)
if s(1) == 0
    lambda = 1;
    curve = struct('lambda',lambda, 'residual_norm',norm(c), ...
        'solution_norm',0, 'curvature',NaN, 'selected',1, 'criterion','zero_kernel');
    return
end
grid = s(1)*logspace(-12,1,161);
scaled = s ./ hypot(s,grid);
rejected = grid ./ hypot(s,grid);
residual = hypot(orthogonal_residual, vecnorm(rejected.^2 .* c,2,1));
solution = vecnorm((scaled ./ hypot(s,grid)) .* c,2,1);

% 在 log(lambda) 的等步长网格上估计 L 曲线曲率。
t = log(grid);
x = log(max(residual,realmin));
y = log(max(solution,realmin));
dx = gradient(x,t);
dy = gradient(y,t);
ddx = gradient(dx,t);
ddy = gradient(dy,t);
curvature = (dx.*ddy - dy.*ddx) ./ (dx.^2 + dy.^2).^(3/2);
% 忽略端点和数值平台上的假拐点。
eligible = isfinite(curvature) & curvature > 0 & dx > 1e-5 & dy < -1e-5;
eligible([1:3,end-2:end]) = false;
criterion = 'l_curve';
if any(eligible)
    indices = find(eligible);
    [~,j] = max(curvature(indices));
    selected = indices(j);
else
    % 零场、近直线曲线等退化情形使用广义交叉验证。
    dof = max(m - sum(scaled.^2,1), eps(m));
    [~,selected] = min(residual ./ dof);
    criterion = 'gcv';
end
lambda = grid(selected);
curve = struct('lambda',grid, 'residual_norm',residual, ...
    'solution_norm',solution, 'curvature',curvature, ...
    'selected',selected, 'criterion',criterion);
end
