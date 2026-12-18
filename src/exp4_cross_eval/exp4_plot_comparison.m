function exp4_plot_comparison(folder,caseId,source,depths,levels,methods,labels,pick,rows,xyz,truth,clean)
% 各方法共用显示尺度，在演示图和接口联调图上注明合成数据。
colors = [0.00 0.38 0.64; 0.00 0.52 0.38; 0.70 0.25 0.11; 0.46 0.32 0.70; 0.30 0.38 0.44];
colors = colors(pick,:);
heading = caseId;
if source == "demo", heading = "Synthetic demo | " + heading; end
if source == "integration", heading = "Synthetic inputs | " + heading; end
n = numel(methods);
rowsA = rows(rows.experiment=="A",:);
rowsB = rows(rows.experiment=="B",:);
rowsC = rows(rows.experiment=="C",:);

fig = new_figure(1280,700);
cleanup = onCleanup(@() close(fig));
tiles = tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');
for d = 1:numel(depths)
    ax = nexttile(tiles);
    hold(ax,'on')
    trend = gobjects(1,n);
    for m = 1:n
        means = zeros(size(levels));
        spread = zeros(size(levels));
        for k = 1:numel(levels)
            y = 100*rowsA.RE(rowsA.eval_z_m==depths(d) & rowsA.method_id==methods(m) & ...
                rowsA.noise_peak_nT==levels(k));
            means(k) = mean(y);
            spread(k) = std(y);
        end
        trend(m) = errorbar(ax,levels,means,spread,'-o','Color',colors(m,:), ...
            'MarkerSize',4,'LineWidth',1.25,'CapSize',4);
    end
    title(ax,depth_title(depths(d)))
    grid(ax,'on')
    xticks(ax,levels)
    xtickangle(ax,30)
    xlim(ax,[-0.2,10.2])
end
key = legend(ax,trend,labels,'Location','southoutside','Orientation','horizontal','NumColumns',3);
key.Layout.Tile = 'south';
xlabel(tiles,'Noise peak per component (nT)')
ylabel(tiles,'Relative error against clean field (%)')
title(tiles,heading+" | A. Noise robustness")
export_pair(tiles,folder,caseId+"_A_noise")
clear cleanup

fig = new_figure(1150,480);
cleanup = onCleanup(@() close(fig));
tiles = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
ax = nexttile(tiles);
comparison = zeros(numel(depths)-1,n);
sparse = zeros(n,2);
for m = 1:n
    for d = 2:numel(depths)
        comparison(d-1,m) = 100*rowsB.RE(rowsB.eval_z_m==depths(d) & rowsB.method_id==methods(m));
    end
    mask = rowsC.method_id==methods(m);
    sparse(m,:) = 100*[rowsC.RE(mask), rowsC.holdout_RE(mask)];
end
bars = bar(ax,comparison,'grouped');
for m = 1:n, bars(m).FaceColor = colors(m,:); end
xticklabels(ax,["-10","-20","-30","+15"])
xlabel(ax,'Evaluation z (m)')
ylabel(ax,'Relative error (%)')
title(ax,'B. Cross-plane extrapolation')
grid(ax,'on')
legend(ax,bars,labels,'Location','northoutside','FontSize',11,'NumColumns',3)
ax = nexttile(tiles);
hold(ax,'on')
bar(ax,(1:n)-0.18,sparse(:,1),0.35,'FaceColor',[0 0.38 0.64])
bar(ax,(1:n)+0.18,sparse(:,2),0.35,'FaceColor',[0.70 0.41 0.12])
xticks(ax,1:n)
xticklabels(ax,labels)
xtickangle(ax,20)
ylabel(ax,'Relative error (%)')
title(ax,'C. Three-track sampling at z = -15 m')
legend(ax,{'All 1681 points','1558 unseen points'},'Location','northoutside', ...
    'Orientation','horizontal')
grid(ax,'on')
title(tiles,heading)
export_pair(tiles,folder,caseId+"_BC_extrapolation_and_tracks")
clear cleanup

sample = 1;
fields = [truth(sample); clean(:,sample)];
peak = max(cellfun(@(B) max(vecnorm(B,2,2)),fields));
[X,Y] = in_grid(xyz{sample});
Z = depths(sample)*ones(size(X));
stride = 1:8:size(X,1);
arrowScale = 5/max(peak,eps);
fig = new_figure(1300,850);
cleanup = onCleanup(@() close(fig));
tiles = tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');
for k = 1:numel(fields)
    ax = nexttile(tiles);
    B = fields{k};
    magnitude = reshape(vecnorm(B,2,2),size(X));
    surf(ax,X,Y,Z,magnitude*1e9,'EdgeColor','none')
    hold(ax,'on')
    component = @(col) reshape(B(:,col),size(X));
    U = component(1); V = component(2); W = component(3);
    % 把向下的箭头整体提到图面上方，保留其长度和方向。
    arrowZ = Z + 0.45 + max(-arrowScale*W,0);
    quiver3(ax,X(stride,stride),Y(stride,stride),arrowZ(stride,stride), ...
        arrowScale*U(stride,stride),arrowScale*V(stride,stride),arrowScale*W(stride,stride),0, ...
        'Color',[0.85 0.08 0.12],'LineWidth',1.25,'MaxHeadSize',0.7)
    view(ax,[-38 28])
    axis(ax,'equal')
    xlim(ax,[-42 42]); ylim(ax,[-42 42]); zlim(ax,depths(sample)+[-6 6])
    xlabel(ax,'x (m)'); ylabel(ax,'y (m)'); zlabel(ax,'z (m)')
    clamped_color(ax,peak*1e9)
    panelNames = ["Reference",labels];
    title(ax,panelNames(k))
end
colormap(fig,parula(256))
c = colorbar(ax); c.Layout.Tile = 'east'; c.Label.String = '|B| (nT)';
title(tiles,heading+" | Clean training plane, z = -15 m")
subtitle(tiles,'Arrow lengths use a common scale across panels')
export_pair(tiles,folder,caseId+"_B_training_field_vectors")
clear cleanup

fig = new_figure(1360,1070);
cleanup = onCleanup(@() close(fig)); %#ok<NASGU>
tiles = tiledlayout(fig,4,n,'TileSpacing','compact','Padding','compact');
% 四个外推平面和全部方法使用同一色标上限。
errors = cell(size(clean));
for d = 2:numel(depths)
    for m = 1:n
        errors{m,d} = 1e9*vecnorm(clean{m,d}-truth{d},2,2);
    end
end
peak = max(vertcat(errors{:}));
for d = 2:numel(depths)
    [X,Y] = in_grid(xyz{d});
    for m = 1:n
        ax = nexttile(tiles);
        imagesc(ax,X(1,:),Y(:,1),reshape(errors{m,d},size(X)))
        axis(ax,'xy','image')
        xticks(ax,[-40 0 40]); yticks(ax,[-40 0 40])
        clamped_color(ax,peak)
        if d == 2, title(ax,labels(m)); end
        if m == 1, ylabel(ax,depth_title(depths(d))); else, yticklabels(ax,[]); end
        if d ~= numel(depths), xticklabels(ax,[]); end
    end
end
colormap(fig,parula(256))
c = colorbar(ax); c.Layout.Tile = 'east'; c.Label.String = '|B_{pred} - B_{ref}| (nT)';
title(tiles,heading+" | B. Spatial residuals")
xlabel(tiles,'x (m)')
ylabel(tiles,'y (m)')
export_pair(tiles,folder,caseId+"_B_spatial_residuals")
end

function fig = new_figure(width,height)
fig = figure('Visible','off','Color','w','Position',[10 10 width height], ...
    'DefaultAxesFontSize',11,'DefaultTextFontSize',11,'DefaultLegendFontSize',11);
end

function [X,Y] = in_grid(points)
X = reshape(points(:,1),41,41);
Y = reshape(points(:,2),41,41);
end

function value = depth_title(depth)
value = "z = " + exp4_depth_label(depth) + " m";
end

function clamped_color(ax,upper)
clim(ax,[0,max(upper,eps)])
end

function export_pair(tiles,folder,name)
exportgraphics(tiles,fullfile(folder,name+".pdf"),'ContentType','vector','BackgroundColor','white')
exportgraphics(tiles,fullfile(folder,name+".png"),'Resolution',300,'BackgroundColor','white')
end
