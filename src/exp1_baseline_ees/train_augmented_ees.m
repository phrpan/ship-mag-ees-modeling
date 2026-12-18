function model = train_augmented_ees(pts_xyz,B_meas,opts)
% 扩展实验：基准艇内圆环 + 三个大半径圆环，联合拟合电流。
% 大环用于近似模型范围以外的宽尺度场，几何位置超出艇体。
% 模型物理范围与原论文固定半径基准不同。
if nargin < 3 || isempty(opts)
    opts = struct();
end
if ~isfield(opts,'current_limit')
    opts.current_limit = 8000;
end
if ~isfield(opts,'iterations')
    opts.iterations = 60;
end
if ~isfield(opts,'rng_seed')
    opts.rng_seed = 2026;
end
if ~isfield(opts,'B_true')
    opts.B_true = [];
end
baseline = train_baseline_ees(pts_xyz,B_meas,opts);
params = baseline.params;
params.center_xyz = [params.center_xyz; zeros(3,3)];
params.radius_m = [params.radius_m(:); 80*ones(3,1)];
params.axis_type = [params.axis_type(:).' 'XYZ'];
params.current_A = [params.current_A(:); zeros(3,1)];
params.num_loops = numel(params.current_A);
A = biot_savart_loop(pts_xyz,params);
target = double(B_meas(:));
% 解析电流提供初始点。边界内的种子交给 EFWA，同时保留基准求解历史。
seed = (A \ target).';
seed = max(-opts.current_limit,min(opts.current_limit,seed));
objective = @(I) 1e16*sum((A*I'-target).^2,1)';
baseline_seed = [baseline.params.current_A(:); zeros(3,1)].';
if objective(baseline_seed) < objective(seed)
    seed = baseline_seed;
end
previous = rng;
restore = onCleanup(@() rng(previous)); %#ok<NASGU>
rng(opts.rng_seed,'twister');
start = tic;
[currents,fitness,history] = efwa_optimizer(objective,seed,opts.current_limit,opts.iterations);
params.current_A = currents(:);
[~,x,y,z] = biot_savart_loop(pts_xyz,params);
metrics = calc_error_metrics([x y z],B_meas,A,opts.B_true);
model = baseline;
model.method_name = 'augmented_ees';
model.runtime_sec = baseline.runtime_sec + toc(start);
model.cond_num = metrics.cond_num;
model.singular_values = metrics.singular_values;
model.train_RE = metrics.RE;
model.train_RRE = metrics.RRE;
model.fitness_F = fitness;
model.baseline_history = baseline.iter_history;
model.augmentation_history = history;
model.params = params;
model.augmentation = struct('radius_m',80,'num_loops',3,...
    'purpose','wide_scale_field_approximation','current_solver','least_squares_seed_plus_EFWA');
end
