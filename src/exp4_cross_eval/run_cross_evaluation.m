function results = run_cross_evaluation(cfg)
% 统一运行实验 A（加噪）、B（跨平面外推）、C（三测线稀疏训练）。
arguments
    cfg.Mode (1,1) string {mustBeMember(cfg.Mode, ["team","demo","integration"])} = "team"
    cfg.RepoRoot (1,1) string = string(fileparts(fileparts(fileparts(mfilename('fullpath')))))
    cfg.Cases (1,:) string {mustBeMember(cfg.Cases, ["case1","case2","case3"])} = ["case1","case2","case3"]
    cfg.NoiseRepeats (1,1) double {mustBeInteger,mustBePositive} = 5
    cfg.Plots (1,1) logical = true
    cfg.MethodOptions (1,1) struct = struct()
    cfg.Methods (1,:) string = ["baseline_ees","improved_vpees","magnetic_ols","magnetic_tikhonov","magnetic_mopso"]
end
assert(~isempty(cfg.Cases) && numel(unique(cfg.Cases)) == numel(cfg.Cases), ...
    "exp4:BadCases", "Cases must be nonempty and unique.")
originalPath = path;
originalRng = rng;
restore = onCleanup(@() restore_session(originalPath, originalRng)); %#ok<NASGU>
addpath(fileparts(mfilename('fullpath')))
rng(2026, 'twister')
depths = [-15, -10, -20, -30, 15];
levels = [0, 0.5, 1, 2, 5, 10];
tags = ["baseline_ees","improved_vpees","magnetic_hybrid","magnetic_hybrid","magnetic_hybrid"];
methods = ["baseline_ees","improved_vpees","magnetic_ols","magnetic_tikhonov","magnetic_mopso"];
solvers = ["","","ols","tikhonov","mopso"];
labels = ["Baseline EES","VP-EES","Magnetic OLS","Magnetic Tikhonov","Magnetic MOPSO"];
output = fullfile(cfg.RepoRoot, "results");
if cfg.Mode == "demo"
    labels = ["Mock EES","Mock VP-EES","Mock OLS","Mock Tikhonov","Mock MOPSO"];
end
[valid, pick] = ismember(cfg.Methods,methods);
assert(~isempty(pick) && all(valid) && numel(unique(pick))==numel(pick), ...
    "exp4:BadMethods", "Methods must be valid and unique.")
methods = methods(pick);
labels = labels(pick);
tags = tags(pick);
solvers = solvers(pick);
if cfg.Mode ~= "team"
    output = fullfile(output,cfg.Mode,"exp4");
end
if cfg.Mode ~= "demo"
    add_team_paths(cfg.RepoRoot, unique(tags))
end
tableDir = fullfile(output, "tables");
figureDir = fullfile(output, "figures", "exp4_cross_eval");
if ~isfolder(tableDir), mkdir(tableDir); end
if cfg.Plots && ~isfolder(figureDir), mkdir(figureDir); end

results = table();
for caseId = cfg.Cases
    caseIndex = str2double(extractAfter(caseId, "case"));
    fprintf('EXP4 %s %s\n', cfg.Mode, caseId)
    xyz = cell(size(depths));
    truth = cell(size(depths));
    for d = 1:numel(depths)
        if cfg.Mode ~= "team"
            [xyz{d},truth{d}] = exp4_demo("field", caseIndex, depths(d));
        else
            filename = fullfile(cfg.RepoRoot, "data", ...
                "sub_"+caseId+"_z"+exp4_depth_label(depths(d))+".csv");
            [xyz{d},truth{d}] = exp4_read_field(filename, depths(d));
        end
    end
    tracks = ismember(xyz{1}(:,2), [-10 0 10]);
    assert(nnz(tracks) == 123, "exp4:BadTracks", "Expected 123 training points.")
    rng(2026 + 1000*caseIndex, 'twister')
    % 相同工况和重复次数共用一份逐分量噪声，各档仅改变幅值。
    noise = 2*rand([size(truth{1}), cfg.NoiseRepeats])-1;
    clean = cell(numel(methods), numel(depths));
    caseRows = table();
    for m = 1:numel(methods)
        opts = struct();
        if isfield(cfg.MethodOptions, methods(m))
            opts = cfg.MethodOptions.(methods(m));
            assert(isstruct(opts) && isscalar(opts), "exp4:BadOptions", ...
                "Expected one options struct for %s.", methods(m))
        end
        if strlength(solvers(m)) > 0, opts.solver = char(solvers(m)); end
        opts.case_id = char(caseId);
        opts.export_model = false;
        if isfield(opts,'B_true'), opts = rmfield(opts,'B_true'); end
        seed = 2026;
        allPoints = true(size(tracks));
        [clean(m,:), timings] = train_predict(cfg.Mode,pick(m),tags(m),opts,xyz,truth{1},allPoints,seed);
        caseRows = [caseRows; score("A",0,1,allPoints,clean(m,:),truth{1},timings)]; %#ok<AGROW>
        caseRows = [caseRows; score("B",0,1,allPoints,clean(m,:),truth{1},timings)]; %#ok<AGROW>
        for level = levels(2:end)
            for trial = 1:cfg.NoiseRepeats
                observed = truth{1} + (level*1e-9)*noise(:,:,trial);
                [prediction, timings] = train_predict(cfg.Mode,pick(m),tags(m),opts,xyz,observed,allPoints,seed);
                caseRows = [caseRows; score("A",level,trial,allPoints,prediction,observed,timings)]; %#ok<AGROW>
            end
        end
        [prediction, timings] = train_predict(cfg.Mode,pick(m),tags(m),opts,xyz(1),truth{1},tracks,seed);
        caseRows = [caseRows; score("C",0,1,tracks,prediction,truth{1},timings)]; %#ok<AGROW>
    end
    results = [results; caseRows]; %#ok<AGROW>
    if cfg.Plots
        exp4_plot_comparison(figureDir, caseId, cfg.Mode, depths, levels, ...
            methods, labels, pick, caseRows, xyz, truth, clean)
    end
end
writetable(results, fullfile(tableDir, "cross_eval_master_table.csv"))
write_three_line(fullfile(tableDir,"cross_eval_three_line.tex"),results,cfg.Cases,methods,labels)

    function rows = score(experiment, level, trial, mask, prediction, observed, timings)
        trainResidual = prediction{1}(mask,:) - observed(mask,:);
        trainSSE = sum(trainResidual.^2, 'all');
        trainRRE = safe_ratio(sqrt(trainSSE), norm(observed(mask,:), 'fro'));
        indices = 1:numel(depths);
        if experiment == "B", indices = 2:numel(depths); end
        if experiment == "C", indices = 1; end
        rows = table();
        for d = indices
            delta = prediction{d}-truth{d};
            magnitude = vecnorm(delta,2,2);
            re = safe_ratio(norm(delta,'fro'), norm(truth{d},'fro'));
            holdoutRE = NaN;
            if experiment == "C"
                holdoutRE = safe_ratio(norm(delta(~mask,:),'fro'),norm(truth{d}(~mask,:),'fro'));
            end
            row = table(cfg.Mode, caseId, experiment, methods(m), level, trial, depths(d), ...
                nnz(mask), size(delta,1), re, mean(magnitude), sqrt(mean(magnitude.^2)), ...
                max(magnitude), holdoutRE, trainRRE, 1e16*trainSSE, timings(1), timings(d+1), timings(end), ...
                'VariableNames', {'data_source','case_id','experiment','method_id','noise_peak_nT', ...
                'repeat','eval_z_m','n_train','n_eval','RE','mean_vector_error_T','vector_RMSE_T', ...
                'max_vector_error_T','holdout_RE','train_RRE','train_fitness','train_sec','predict_sec','cond_num'});
            rows = [rows; row]; %#ok<AGROW>
        end
    end
end

function [prediction, timings] = train_predict(mode,m,tag,opts,xyz,observed,mask,seed)
rng(seed,'twister')
started = tic;
if mode == "demo"
    model = exp4_demo("train", m, xyz{1}(mask,:), observed(mask,:));
else
    model = feval("train_"+tag, xyz{1}(mask,:), observed(mask,:), opts);
end
trainTime = toc(started);
assert(isstruct(model) && isscalar(model), "exp4:BadModel", "Invalid model from %s.", tag)
condition = NaN;
if isfield(model,'cond_num')
    validateattributes(model.cond_num, {'numeric'}, {'scalar','real','nonnegative'})
    condition = model.cond_num;
end
prediction = cell(size(xyz));
predictTime = zeros(size(xyz));
for d = 1:numel(xyz)
    started = tic;
    if mode == "demo"
        B = exp4_demo("predict", model, xyz{d});
    else
        B = feval("predict_"+tag, model, xyz{d});
    end
    predictTime(d) = toc(started);
    validateattributes(B, {'numeric'}, {'real','finite','size',size(xyz{d})}, ...
        'run_cross_evaluation', char("prediction from "+tag))
    prediction{d} = B;
end
timings = [trainTime, predictTime, condition];
end

function value = safe_ratio(numerator, denominator)
value = NaN;
if denominator ~= 0, value = numerator / denominator; end
end

function write_three_line(filename,rows,cases,methods,labels)
% 保留逐重复 CSV，同时导出便于合稿的 booktabs 三线表。
[file,message] = fopen(filename,'w','n','UTF-8');
assert(file>=0, "exp4:TableWriteFailed", "%s", message)
closeFile = onCleanup(@() fclose(file)); %#ok<NASGU>
lines = ["% Source: "+rows.data_source(1)+"; all numerical cells are percentages.", ...
    "\begin{tabular}{llrrrrrrr}", "\toprule", ...
    "Case & Method & A: 10 nT & B: $-10$ m & B: $-20$ m & B: $-30$ m & B: $+15$ m & C: Full & C: Holdout \\", ...
    "\midrule"];
for line = lines
    fprintf(file,'%s\n',line);
end
for caseId = cases
    for m = 1:numel(methods)
        r = rows(rows.case_id==caseId & rows.method_id==methods(m),:);
        a = 100*r.RE(r.experiment=="A" & r.noise_peak_nT==10 & r.eval_z_m==-15);
        b = 100*r.RE(r.experiment=="B");
        c = 100*[r.RE(r.experiment=="C"),r.holdout_RE(r.experiment=="C")];
        fprintf(file,'%s & %s & %.2f $%s$ %.2f',caseId,labels(m),mean(a),'\pm',std(a));
        fprintf(file,' & %.2f',[b.' c]);
        fprintf(file,' %s\n','\\');
    end
end
fprintf(file,'%s\n%s\n','\bottomrule','\end{tabular}');
end

function add_team_paths(root, tags)
for folder = ["common","exp1_baseline_ees","exp2_improved_ees","exp3_magnetic_dipole"]
    directory = fullfile(root, "src", folder);
    if isfolder(directory), addpath(directory); end
end
required = ["train_"+tags, "predict_"+tags];
missing = required(arrayfun(@(name) isempty(which(name)), required));
assert(isempty(missing), "exp4:MissingModels", ...
    "Missing team MATLAB interfaces: %s. Use Mode='demo' for synthetic checks.", strjoin(missing,", "))
end

function restore_session(savedPath, savedRng)
path(savedPath)
rng(savedRng)
end
