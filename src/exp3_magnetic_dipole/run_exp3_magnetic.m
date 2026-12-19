function summary = run_exp3_magnetic(mode, repo_root)
%RUN_EXP3_MAGNETIC 运行磁偶极子与旋转椭球混合源反演、奇异值病态扫描及正则化对比实验。
% mode='synthetic' 将解析合成场自检结果写入临时回归目录。
% mode='comsol' 读取 data/ 下的标准三维有限元正演数据并输出正式模型与图表。

arguments
    mode (1,:) char {mustBeMember(mode,{'synthetic','comsol'})} = 'synthetic'
    repo_root (1,:) char = fileparts(fileparts(fileparts(mfilename('fullpath'))))
end
if strcmp(mode,'synthetic')
    case_ids = {'synthetic'};
    output_root = fullfile(repo_root,'results','exp3_magnetic_synthetic');
    paths = make_paths(output_root,'');
else
    case_ids = {'case1','case2','case3'};
    paths = make_paths(fullfile(repo_root,'results'),'exp3_magnetic');
end

% 先加载和验证全部输入，再写出任何结果。
data = cell(size(case_ids));
for i = 1:numel(case_ids)
    if strcmp(mode,'synthetic')
        data{i} = synthetic_data();
    else
        data{i} = load_case(repo_root,case_ids{i});
    end
end
for path = struct2cell(paths).'
    if ~isfolder(path{1})
        mkdir(path{1});
    end
end

summary = table();
for i = 1:numel(case_ids)
    case_id = case_ids{i};
    sample = data{i};
    fit_pts = sample.pts{1};
    B_fit = sample.B{1};
    stream = RandStream('mt19937ar','Seed',2026);
    noise_bound_T = 1e-9;
    noise = noise_bound_T*(2*rand(stream,size(B_fit)) - 1);
    noisy = B_fit + noise;
    report = scan_conditioning(sample,noisy,case_id);
    tags = {'ols','tikhonov','mopso'};
    comparison = table();
    for j = 1:numel(tags)
        opts = struct('solver',tags{j}, 'case_id',case_id, 'seed',2026);
        % 正式模型统一用主建模面基准值训练，带噪模型另做指标，
        % 交给横向评测的文件始终保存基准训练模型。
        model = train_magnetic_hybrid(fit_pts,B_fit,opts);
        noisy_model = train_magnetic_hybrid(fit_pts,noisy,opts);
        for k = 1:numel(sample.z_m)
            clean_pred = predict_magnetic_hybrid(model,sample.pts{k});
            noisy_pred = predict_magnetic_hybrid(noisy_model,sample.pts{k});
            comparison = [comparison; table( ...
                string(case_id),string(model.method_name),sample.z_m(k), ...
                size(model.params.dipole_centers_m,1), ...
                model.runtime_sec,model.cond_num,model.train_RE, ...
                magnetic_relative_error(clean_pred,sample.B{k}), ...
                magnetic_relative_error(noisy_pred,sample.B{k}), ...
                'VariableNames',{'case_id','method_name','z_m','dipole_count', ...
                'train_sec','cond_num','train_RE','clean_RE','noisy_RE'})]; %#ok<AGROW>
        end
        save(fullfile(paths.models,sprintf('model_%s_%s.mat',model.method_name,case_id)), ...
            'model');
        report.fits.(tags{j}) = model;
        report.noisy_fits.(tags{j}) = noisy_model;
    end
    report.noise_bound_T = noise_bound_T;
    report.noise_T = noise;
    report.sample = sample;
    report.comparison = comparison;
    export_magnetic_experiment(paths,case_id,report);
    summary = [summary;comparison]; %#ok<AGROW>
end

writetable(summary,fullfile(paths.tables,'magnetic_solver_summary.csv'));
fprintf('磁性混合源对比实验完成，数据类型 %s，模型 %d 个，汇总 %d 行。\n', ...
    mode,3*numel(case_ids),height(summary));
end

function paths = make_paths(root,module)
paths = struct('models',fullfile(root,'models'), ...
    'tables',fullfile(root,'tables',module), 'figures',fullfile(root,'figures',module));
end

function sample = load_case(root,case_id)
depths = [-15,-10,-20,-30,15];
names = {'x_m','y_m','z_m','Bx_T','By_T','Bz_T'};
[grid_x,grid_y] = ndgrid(-40:2:40,-40:2:40);
expected_xy = sortrows([grid_x(:),grid_y(:)]);
sample = struct('z_m',depths, 'pts',{cell(size(depths))}, 'B',{cell(size(depths))});
for k = 1:numel(depths)
    file = fullfile(root,'data',sprintf('sub_%s_z%+d.csv',case_id,depths(k)));
    if ~isfile(file)
        error('magnetic_hybrid:MissingComsolData', '缺少标准磁场数据文件 %s。',file);
    end
    data = readtable(file,'Delimiter',',','VariableNamingRule','preserve');
    if ~isequal(data.Properties.VariableNames,names) || ...
            ~all(varfun(@isnumeric,data,'OutputFormat','uniform'))
        error('magnetic_hybrid:InvalidComsolData', 'CSV 表头或数据类型有误 %s。',file);
    end
    values = data{:,:};
    if size(values,1) ~= size(expected_xy,1) || ...
            any(~isfinite(values(:))) || any(abs(values(:,3)-depths(k)) > 1e-8) || ...
            any(abs(sortrows(values(:,1:2))-expected_xy) > 1e-8,'all')
        error('magnetic_hybrid:InvalidComsolData', 'CSV 表头、坐标网格或数值有误 %s。',file);
    end
    sample.pts{k} = values(:,1:3);
    sample.B{k} = values(:,4:6);
end
end

function sample = synthetic_data()
% 简化的数学自检场。源配置固定，横向/垂向偏置用于引入模型差异。
depths = [-15,-10,-20,-30,15];
[x,y] = ndgrid(-40:4:40,-40:4:40);
centers = [-9,0.3,0; -2,-0.6,0.2; 4,0.4,-0.1; 11,0,0.5];
moments = [950;-340;1300;-620;440;-900;830;-470;1120; ...
    -760;605;-730;4600;-2200;2800];
sample = struct('z_m',depths, 'pts',{cell(size(depths))}, 'B',{cell(size(depths))});
for k = 1:numel(depths)
    pts = [x(:),y(:),repmat(depths(k),numel(x),1)];
    F = [dipole_array_kernel(pts,centers),ellipsoid_kernel(pts)];
    sample.pts{k} = pts;
    sample.B{k} = reshape(F*moments,[],3);
end
end

function report = scan_conditioning(sample,noisy,case_id)
train_pts = sample.pts{1};
validation_pts = sample.pts{2};
counts = (3:25).';
spectrum = NaN(numel(counts),3*(max(counts)+1));
n = numel(counts);
values = zeros(n,9);
layouts = cell(n,1);
moment_components = cell(n,1);
for k = 1:n
    opts = struct('solver','ols', 'num_dipoles',counts(k), 'case_id',case_id);
    clean = train_magnetic_hybrid(train_pts,sample.B{1},opts);
    fit = train_magnetic_hybrid(train_pts,noisy,opts);
    opts.solver = 'tikhonov';
    regular = train_magnetic_hybrid(train_pts,noisy,opts);
    field_clean = predict_magnetic_hybrid(clean,validation_pts);
    field_noisy = predict_magnetic_hybrid(fit,validation_pts);
    field_regular = predict_magnetic_hybrid(regular,validation_pts);
    layouts{k} = fit.params.dipole_centers_m;
    moment_components{k} = reshape(fit.params.moments_Am2(1:3*counts(k)),3,[]).';
    s = fit.singular_values;
    spectrum(k,1:numel(s)) = s/s(1);
    values(k,:) = [counts(k),fit.cond_num,fit.params.effective_rank,fit.train_RE, ...
        magnetic_relative_error(field_clean,sample.B{2}), ...
        magnetic_relative_error(field_noisy,sample.B{2}), ...
        norm(fit.params.moments_Am2), ...
        magnetic_relative_error(field_regular,sample.B{2}), ...
        norm(regular.params.moments_Am2)];
end
report.scan = array2table(values,'VariableNames',{'dipole_count','cond_num', ...
    'effective_rank','noisy_train_RE','clean_validation_RE','noisy_validation_RE', ...
    'noisy_moment_norm_Am2','tikhonov_noisy_validation_RE','tikhonov_moment_norm_Am2'});
report.normalized_spectrum = spectrum;
report.scan_dipole_centers_m = layouts;
report.scan_ols_dipole_moments_Am2 = moment_components;
end
