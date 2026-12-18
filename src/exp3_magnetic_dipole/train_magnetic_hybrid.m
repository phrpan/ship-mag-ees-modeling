function model = train_magnetic_hybrid(pts_xyz, B_meas, opts)
%TRAIN_MAGNETIC_HYBRID 拟合点偶极子阵列与均匀磁化旋转椭球的混合模型。
% 行对应测点，位置量用 m，磁感应强度用 T。opts.solver 支持
% 'ols'、'tikhonov'（默认）与 'mopso'。其他选项见本目录 README。

arguments
    pts_xyz (:,3) double {mustBeReal,mustBeFinite,mustBeNonempty}
    B_meas (:,3) double {mustBeReal,mustBeFinite,mustBeNonempty}
    opts (1,1) struct = struct()
end
if size(pts_xyz,1) ~= size(B_meas,1)
    error('magnetic_hybrid:RowMismatch', 'pts_xyz 与 B_meas 必须有相同的行数。');
end
start_time = tic;
solver = validatestring(option(opts,'solver','tikhonov'), {'ols','tikhonov','mopso'});
axes_m = option(opts,'ellipsoid_semiaxes_m',[16,2.5]);
center = option(opts,'ellipsoid_center_m',[0,0,0]);
E = ellipsoid_kernel(pts_xyz, axes_m, center);
field = B_meas(:);
bounds = option(opts,'dipole_bounds_m',center(1) + [-0.8,0.8]*axes_m(1));
validateattributes(bounds, {'double'}, {'size',[1,2],'real','finite','increasing'});
diagnostics = struct();

if strcmp(solver,'mopso')
    if isfield(opts,'dipole_centers_m')
        error('magnetic_hybrid:FixedCentersWithMopso', ...
            'MOPSO 搜索源位置，请用 dipole_bounds_m 指定搜索范围。');
    end
    objective = @(locations) evaluate_layout(locations, center, pts_xyz, E, field);
    option_names = fieldnames(opts);
    search_options = startsWith(option_names,'mopso_') | strcmp(option_names,'seed');
    search_args = namedargs2cell(rmfield(opts,option_names(~search_options)));
    [locations, diagnostics] = search_magnetic_layout(objective,bounds,search_args{:});
    centers = axial_centers(locations,center);
    linear_solver = 'ols';
else
    count = option(opts,'num_dipoles',5);
    validateattributes(count, {'numeric'}, {'scalar','integer','positive','finite'});
    if count == 1
        locations = mean(bounds);
    else
        locations = linspace(bounds(1),bounds(2),count);
    end
    centers = option(opts,'dipole_centers_m',axial_centers(locations,center));
    linear_solver = solver;
end
validateattributes(centers, {'double'}, {'2d','ncols',3,'real','finite','nonempty'});
lambda = option(opts,'lambda',[]);
if strcmp(linear_solver,'tikhonov') && ~isempty(lambda)
    validateattributes(lambda, {'double'}, {'scalar','positive','finite'});
end
F = [dipole_array_kernel(pts_xyz,centers), E];
[moments, fit] = solve_magnetic_system(F,field,linear_solver,lambda);

params = struct('dipole_centers_m',centers, 'ellipsoid_semiaxes_m',axes_m, ...
    'ellipsoid_center_m',center, 'moments_Am2',moments, 'solver',solver, ...
    'lambda',fit.lambda, 'effective_rank',fit.rank);
diagnostics.l_curve = fit.l_curve;
model = struct('method_name',['magnetic_',solver], ...
    'case_id',char(string(option(opts,'case_id','unspecified'))), ...
    'runtime_sec',toc(start_time), 'cond_num',fit.cond_num, ...
    'singular_values',fit.singular_values, 'train_RE',fit.train_RE, ...
    'iter_history',diagnostics, 'params',params);
end

function values = evaluate_layout(x, center, pts, E, field)
F = [dipole_array_kernel(pts,axial_centers(x,center)), E];
[~,fit] = solve_magnetic_system(F,field,'ols',[]);
values = [fit.train_RE, log10(min(fit.cond_num,realmax))];
end

function centers = axial_centers(x,center)
centers = [x(:), repmat(center(2:3),numel(x),1)];
end

function value = option(opts,name,default_value)
value = default_value;
if isfield(opts,name)
    value = opts.(name);
end
end
