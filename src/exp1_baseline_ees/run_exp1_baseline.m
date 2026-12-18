function summary = run_exp1_baseline(source,opts)
% smoke 快速自检，proxy 三工况联调，formal 正式数据。每次新建结果目录。
if nargin==0
    source = 'smoke';
end
source = validatestring(source,{'smoke','proxy','formal'});
if nargin < 2 || isempty(opts)
    opts = struct();
end
here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
oldPath = path;
restore = onCleanup(@() path(oldPath));
addpath(fullfile(root,'src','common'),here);
test_common_operators();
cases = 1:3;
folder = fullfile(root,'comsol','forward_submarine','proxy_exports');
prefix = 'proxy_';
if strcmp(source,'smoke')
    cases = 1;
    opts.iterations = 3;
    opts.generations = 2;
elseif strcmp(source,'formal')
    folder = fullfile(root,'data');
    prefix = '';
end
for k = cases
    file = fullfile(folder,sprintf('%ssub_case%d_z-15.csv',prefix,k));
    assert(isfile(file),'缺少输入文件 %s',file);
    T = readtable(file);
    assert(isequal(T.Properties.VariableNames,{'x_m','y_m','z_m','Bx_T','By_T','Bz_T'}));
    data = T{:,:};
    [x,y] = meshgrid(-40:2:40);
    assert(all(isfinite(data),'all') && all(data(:,3)==-15) && ...
        isequal(sortrows(data(:,1:2)),sortrows([x(:),y(:)])),'采样平面或网格错误');
    inputs{k} = data; %#ok<AGROW>
end
out = tempname(fullfile(root,'results'));
[~,runID] = fileparts(out);
out = fullfile(root,'results','exp1_runs',[source '_' runID]);
mkdir(out);
fprintf('Output: %s\n',out);
for k = cases
    opts.case_id = sprintf('case%d',k);
    pts = inputs{k}(:,1:3);
    B = inputs{k}(:,4:6);
    model = train_baseline_ees(pts,B,opts);
    if strcmp(source,'formal')
        model.data_source = 'comsol_proxy_simulation';
    else
        model.data_source = source;
    end
    model.input_file = sprintf('%ssub_case%d_z-15.csv',prefix,k);
    modelFile = fullfile(out,['model_baseline_ees_' opts.case_id '.mat']);
    save(modelFile,'model');
    saved = load(modelFile,'model');
    pred = predict_baseline_ees(saved.model,pts);
    err = norm(pred-B,'fro')/max(norm(B,'fro'),realmin);
    assert(abs(err-model.train_RE)<1e-10,'模型回读误差不一致');
    loops = coil_table(model.params);
    csv = fullfile(out,['coils_baseline_ees_' opts.case_id '.csv']);
    writetable(loops,csv);
    back = readtable(csv);
    [~,bx,by,bz] = biot_savart_loop(pts,back);
    assert(norm([bx by bz]-pred,'fro')<=1e-10*max(norm(pred,'fro'),realmin),'线圈表回读失败');
    write_history(model,pts,B,out);
    rows(k,:) = [k model.best_generation 100*err model.runtime_sec]; %#ok<AGROW>
end
summary = array2table(rows,'VariableNames',{'case_id','best_generation','RE_percent','seconds'});
writetable(summary,fullfile(out,'summary.csv'));
disp(summary)
% 所有工况校验成功后才输出正式交接文件。
if strcmp(source,'formal')
    modelDir = fullfile(root,'results','models');
    figDir = fullfile(root,'results','figures','exp1_baseline');
    if ~isfolder(figDir)
        mkdir(figDir);
    end
    targets = {modelDir,modelDir,figDir,figDir,figDir};
    patterns = {'model_*.mat','coils_*.csv','*.png','*.pdf','history_*.csv'};
    for i = 1:numel(patterns)
        entries = dir(fullfile(out,patterns{i}));
        for j = 1:numel(entries)
            assert(~isfile(fullfile(targets{i},entries(j).name)),...
                '已有同名文件。新结果保存在 %s，请人工比较版本。',out);
        end
    end
    for i = 1:numel(patterns)
        copyfile(fullfile(out,patterns{i}),targets{i});
    end
end
end

function T = coil_table(p)
T = table((1:p.num_loops)',cellstr(p.axis_type(:)),p.center_xyz(:,1),...
    p.center_xyz(:,2),p.center_xyz(:,3),p.radius_m,p.current_A,...
    'VariableNames',{'loop_id','axis_type','center_x_m','center_y_m','center_z_m','radius_m','current_A'});
end

function write_history(model,pts,B,out)
hist = model.iter_history;
fig = figure('Visible','off','Position',[20 20 1250 730]);
cleanup = onCleanup(@() close(fig));
tiles = tiledlayout(fig,2,ceil((numel(hist)+1)/2),'TileSpacing','loose','Padding','loose');

[~,order] = sortrows(pts,[1 2]);
idx = reshape(order,41,41);
idx = idx(1:4:end,1:4:end);
idx = idx(:);
scale = 6/max(max(vecnorm(B,2,2)),realmin);
for g = 0:numel(hist)
    if g==0
        field = B;
        caption = sprintf('%s | %s | Reference',model.case_id,model.data_source);
    else
        p = hist(g).params;
        field = predict_baseline_ees(hist(g),pts);
        caption = sprintf('Gen %d | RE %.2f%%',g,100*hist(g).RE);
        T = coil_table(p);
        T.generation = repmat(g,height(T),1);
        T.fitness_F = repmat(hist(g).fitness_F,height(T),1);
        T.RE_percent = repmat(100*hist(g).RE,height(T),1);
        tables{g} = T; %#ok<AGROW>
    end
    ax = nexttile(tiles);
    q = scale*field(idx,:);
    quiver3(ax,pts(idx,1),pts(idx,2),pts(idx,3),q(:,1),q(:,2),q(:,3),0,'LineWidth',1.1,'Color',[0.04 0.29 0.56]);
    view(ax,35,36);
    axis(ax,'equal');
    xlim(ax,[-45 45]); ylim(ax,[-45 45]); zlim(ax,[-24 -6]);
    xlabel(ax,'x (m)'); ylabel(ax,'y (m)'); zlabel(ax,'z (m)');
    title(ax,caption);
end
base = fullfile(out,['history_' model.case_id]);
writetable(vertcat(tables{:}),[base '.csv']);
drawnow;
exportgraphics(fig,[base '.png'],'Resolution',200);
exportgraphics(fig,[base '.pdf'],'ContentType','vector');
end

