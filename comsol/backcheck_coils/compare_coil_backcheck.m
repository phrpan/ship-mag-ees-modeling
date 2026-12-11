function metrics = compare_coil_backcheck(caseId, method, cfg)
% 逐坐标对齐并比较 COMSOL 线圈场、积分场和铁磁艇体参考场。
arguments
    caseId (1,1) string {mustBeMember(caseId,["case1","case2","case3"])}
    method (1,1) string
    cfg.RepoRoot (1,1) string = string(fileparts(fileparts(fileparts(mfilename('fullpath')))))
    cfg.TruthDir (1,1) string = ""
    cfg.CoilFieldDir (1,1) string = ""
    cfg.CoilCsv (1,1) string = ""
    cfg.Depths (1,:) double {mustBeMember(cfg.Depths,[-15,-10,-20,-30,15])} = [-15,-10,-20,-30,15]
    cfg.Mode (1,1) string {mustBeMember(cfg.Mode,["fem","demo"])} = "fem"
    cfg.Plots (1,1) logical = true
end
assert(~isempty(regexp(method,'^[A-Za-z0-9_]+$','once')), "exp4:BadMethod", ...
    "Use only letters, digits or underscores in the method ID.")
assert(~isempty(cfg.Depths) && numel(unique(cfg.Depths))==numel(cfg.Depths), ...
    "exp4:BadDepths", "Depths must be nonempty and unique.")
if strlength(cfg.TruthDir)==0, cfg.TruthDir=fullfile(cfg.RepoRoot,"data"); end
if strlength(cfg.CoilFieldDir)==0
    cfg.CoilFieldDir=fullfile(cfg.RepoRoot,"results","backcheck","fields");
end
originalPath = path;
restore = onCleanup(@() path(originalPath)); %#ok<NASGU>
addpath(fullfile(cfg.RepoRoot,"src","exp4_cross_eval"))
out = fullfile(cfg.RepoRoot,"results","backcheck");
if cfg.Mode=="demo", out=fullfile(cfg.RepoRoot,"results","demo","exp4","backcheck"); end
if ~isfolder(out), mkdir(out); end
if strlength(cfg.CoilCsv)>0
    [coils,normals] = read_ees_coils(cfg.CoilCsv);
end
metrics = table();
for depth = cfg.Depths
    suffix = "_"+caseId+"_z"+exp4_depth_label(depth)+".csv";
    [xyz,truth] = exp4_read_field(fullfile(cfg.TruthDir,"sub"+suffix),depth);
    [~,candidate] = exp4_read_field(fullfile(cfg.CoilFieldDir,"coil_"+method+suffix),depth);
    metrics = [metrics; measure(candidate,truth,"coil_field_vs_truth")]; %#ok<AGROW>
    analytic = [];
    if strlength(cfg.CoilCsv)>0
        analytic = ees_coil_field(coils,normals,xyz);
        metrics = [metrics; measure(candidate,analytic,"coil_field_vs_biot_savart"); ...
            measure(analytic,truth,"biot_savart_vs_truth")]; %#ok<AGROW>
    end
    if cfg.Plots && depth == -15
        plot_backcheck(out,caseId,method,cfg.Mode,xyz,truth,candidate,analytic)
    end
end
writetable(metrics,fullfile(out,"coil_backcheck_metrics_"+method+"_"+caseId+".csv"))

    function row = measure(estimated,reference,pair)
        delta = estimated-reference;
        e = vecnorm(delta,2,2);
        denom = norm(reference,'fro');
        relative = NaN;
        if denom ~= 0, relative = norm(delta,'fro')/denom; end
        keel = xyz(:,2)==0;
        component = sqrt(mean(delta.^2,1));
        row = table(cfg.Mode,caseId,method,pair,depth,numel(e),relative, ...
            mean(e),sqrt(mean(e.^2)),max(e),sqrt(mean(e(keel).^2)), ...
            component(1),component(2),component(3),'VariableNames', ...
            {'data_source','case_id','method_id','comparison','z_m','n_points','RE', ...
            'mean_vector_error_T','vector_RMSE_T','max_vector_error_T','keel_RMSE_T', ...
            'Bx_RMSE_T','By_RMSE_T','Bz_RMSE_T'});
    end
end

function plot_backcheck(out,caseId,method,mode,xyz,truth,candidate,analytic)
label = "COMSOL mf";
heading = caseId+" | "+strrep(method,"_"," ");
if mode=="demo"
    label = "Synthetic candidate";
    heading = "Synthetic demo | "+heading;
end
fig = figure('Visible','off','Color','w','Position',[10 10 1260 730], ...
    'DefaultAxesFontSize',11,'DefaultTextFontSize',11,'DefaultLegendFontSize',11);
closeFigure = onCleanup(@() close(fig)); %#ok<NASGU>
tiles = tiledlayout(fig,2,3,'TileSpacing','compact','Padding','loose');
X = reshape(xyz(:,1),41,41);
Y = reshape(xyz(:,2),41,41);
t = 1e9*vecnorm(truth,2,2);
c = 1e9*vecnorm(candidate,2,2);
residual = 1e9*vecnorm(candidate-truth,2,2);
maps = {t,c,residual};
mapLabel = ["Reference |B|",label+" |B|","Vector error"];
for k = 1:3
    ax = nexttile(tiles);
    imagesc(ax,X(1,:),Y(:,1),reshape(maps{k},size(X)))
    axis(ax,'xy','image')
    xlabel(ax,'x (m)'); ylabel(ax,'y (m)')
    title(ax,mapLabel(k))
    cb = colorbar(ax); cb.Label.String = 'nT';
    if k < 3, clim(ax,[0 max([t;c;eps])]); end
end
lineMask = xyz(:,2)==0;
component = ["B_x","B_y","B_z"];
keelValues = [truth(lineMask,:); candidate(lineMask,:)];
if ~isempty(analytic), keelValues = [keelValues; analytic(lineMask,:)]; end
keelLimit = max(1e9*max(abs(keelValues),[],'all'),eps);
for k = 1:3
    ax = nexttile(tiles);
    plot(ax,xyz(lineMask,1),truth(lineMask,k)*1e9,'k-','LineWidth',1.4)
    hold(ax,'on')
    plot(ax,xyz(lineMask,1),candidate(lineMask,k)*1e9,'--','Color',[0 0.39 0.67],'LineWidth',1.4)
    legends = ["Reference",label];
    if ~isempty(analytic)
        plot(ax,xyz(lineMask,1),analytic(lineMask,k)*1e9,':','Color',[0.68 0.15 0.12],'LineWidth',1.4)
        legends(end+1) = "Biot-Savart";
    end
    grid(ax,'on')
    ylim(ax,1.05*[-keelLimit,keelLimit])
    xlabel(ax,'x (m)'); ylabel(ax,component(k)+" (nT)")
    if k==3
        key = legend(ax,legends,'Orientation','horizontal');
        key.Layout.Tile = 'south';
    end
end
title(tiles,{char(heading+" | Slice and keel at z = -15 m");' '})
prefix = fullfile(out,"coil_backcheck_"+method+"_"+caseId);
exportgraphics(tiles,prefix+".pdf",'ContentType','vector','BackgroundColor','white')
exportgraphics(tiles,prefix+".png",'Resolution',300,'BackgroundColor','white')
end
