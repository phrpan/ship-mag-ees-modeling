function model = train_baseline_ees(pts_xyz,B_meas,opts)
% 教学基准。外层按坐标轮流扫描整数位置，内层 EFWA 优化电流。
% 调用前将 src/common 与本目录加入路径。
if nargin<3
    opts = struct();
end
defaults = struct('case_id','custom','rng_seed',2026,'generations',5,...
    'iterations',60,'current_limit',8000,'B_true',[]);
names = fieldnames(defaults);
for i = 1:numel(names)
    if ~isfield(opts,names{i})
        opts.(names{i}) = defaults.(names{i});
    end
end
validateattributes(pts_xyz,{'double','single'},{'real','finite','nonempty','ncols',3});
validateattributes(B_meas,{'double','single'},{'real','finite','size',size(pts_xyz)});
validateattributes(opts.generations,{'numeric'},{'scalar','integer','>=',1,'<=',12});
validateattributes(opts.iterations,{'numeric'},{'scalar','integer','positive'});
validateattributes(opts.current_limit,{'numeric'},{'scalar','real','finite','positive'});
previous = rng;
restore = onCleanup(@() rng(previous));
rng(opts.rng_seed,'twister');
start = tic;
target = double(B_meas(:));
grid = (-16:16)';
width = numel(grid);
centers = repmat([grid zeros(width,2)],3,1);
labels = repelem('XYZ',width);
bank = struct('center_xyz',centers,'axis_type',labels,'radius_m',2.5);
A = biot_savart_loop(pts_xyz,bank);
% 一次 QR 压缩保留残差范数，避免每个候选解遍历全部采样点。
[~,R] = qr([A target],0);
D = R(:,1:end-1);
b = R(:,end);
selected = find(centers(:,1)==0)';
currents = zeros(1,3);
for gen = 1:opts.generations
    if gen>1
        residual = b-D(:,selected)*currents';
        strength = abs(currents).*vecnorm(D(:,selected));
        [weak,j] = min(strength);
        if gen>2 && weak<0.01*max(strength) && numel(selected)>2
            selected(j) = [];
            currents(j) = [];
            residual = b-D(:,selected)*currents';
        end
        gain = abs(residual'*D)./max(vecnorm(D),realmin);
        gain(selected) = -Inf;
        [~,next] = max(gain);
        selected(end+1) = next;
        currents(end+1) = 0;
    end
    for j = 1:numel(selected)
        candidates = find(labels==labels(selected(j)));
        candidates = setdiff(candidates,selected([1:j-1 j+1:end]));
        bestScore = Inf;
        trial = selected;
        for idx = candidates(:)'
            trial(j) = idx;
            kernel = D(:,trial);
            objective = @(I) 1e16*sum((kernel*I'-b).^2,1)';
            [I,score,trace] = efwa_optimizer(objective,currents,opts.current_limit,opts.iterations);
            if score<bestScore
                bestScore = score;
                bestIdx = idx;
                bestI = I;
                bestTrace = trace;
            end
        end
        selected(j) = bestIdx;
        currents = bestI;
    end
    params = struct('num_loops',numel(selected),'axis_type',labels(selected),...
        'center_xyz',centers(selected,:),'radius_m',2.5*ones(numel(selected),1),...
        'current_A',currents(:));
    fit = reshape(A(:,selected)*currents(:),[],3);
    stats = calc_error_metrics(fit,B_meas,A(:,selected),opts.B_true);
    history(gen) = struct('generation',gen,'params',params,'fitness_F',stats.fitness_F,...
        'RRE',stats.RRE,'RE',stats.RE,'inner_trace',bestTrace); %#ok<AGROW>
end
[~,chosen] = min([history.fitness_F]);
params = history(chosen).params;
[H,x,y,z] = biot_savart_loop(pts_xyz,params);
stats = calc_error_metrics([x y z],B_meas,H,opts.B_true);
model = struct('method_name','baseline_ees','case_id',opts.case_id,...
    'runtime_sec',toc(start),'cond_num',stats.cond_num,'singular_values',stats.singular_values,...
    'train_RE',stats.RE,'train_RRE',stats.RRE,'fitness_F',stats.fitness_F,...
    'iter_history',history,'params',params,'best_generation',chosen);
end

