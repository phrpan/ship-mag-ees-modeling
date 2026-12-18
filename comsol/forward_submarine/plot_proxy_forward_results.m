function plot_proxy_forward_results(dataDir, filePrefix, figurePrefix)
%PLOT_PROXY_FORWARD_RESULTS Plot the explicitly labeled proxy simulation.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
if nargin < 1 || isempty(dataDir)
    dataDir = fullfile(scriptDir, 'proxy_exports');
end
if nargin < 2 || isempty(filePrefix)
    filePrefix = 'proxy_sub';
end
if nargin < 3 || isempty(figurePrefix)
    figurePrefix = 'proxy';
end
figureDir = fullfile(repoRoot, 'results', 'figures', 'forward_fem');
if ~isfolder(figureDir)
    mkdir(figureDir);
end

sampleAxis = -40:2:40;
[xGrid, yGrid] = meshgrid(sampleAxis, sampleAxis);
[bxMain, byMain, bzMain] = read_proxy_plane(dataDir, filePrefix, -15);
magnitude_nT = 1e9 * sqrt(bxMain.^2 + byMain.^2 + bzMain.^2);

fig = figure('Visible', 'off', 'Color', 'w');
set(fig, 'InvertHardcopy', 'off');
imagesc(sampleAxis, sampleAxis, magnitude_nT);
set(gca, 'YDir', 'normal');
axis equal tight;
hold on;
horizontalMagnitude = hypot(bxMain, byMain);
u = bxMain ./ max(horizontalMagnitude, eps);
v = byMain ./ max(horizontalMagnitude, eps);
quiver(xGrid(1:4:end, 1:4:end), yGrid(1:4:end, 1:4:end), ...
    u(1:4:end, 1:4:end), v(1:4:end, 1:4:end), 0.55, ...
    'Color', 'k', 'LineWidth', 0.7);
hold off;
colormap(turbo);
style_axes(gca);
colorbarHandle = colorbar;
colorbarHandle.Color = 'k';
xlabel('x (m)', 'Color', 'k');
ylabel('y (m)', 'Color', 'k');
title('Simulated proxy reduced-field magnitude and direction, z = -15 m', ...
    'Color', 'k');
save_figure(fig, figureDir, [figurePrefix, '_field_map_z-15']);

belowWaterPlanes = [-30, -20, -15, -10];
fieldSize = [numel(sampleAxis), numel(sampleAxis), numel(belowWaterPlanes)];
bxVolume = zeros(fieldSize);
byVolume = zeros(fieldSize);
bzVolume = zeros(fieldSize);
for planeIndex = 1:numel(belowWaterPlanes)
    [bxVolume(:, :, planeIndex), byVolume(:, :, planeIndex), ...
        bzVolume(:, :, planeIndex)] = ...
        read_proxy_plane(dataDir, filePrefix, belowWaterPlanes(planeIndex));
end
fieldMagnitude = sqrt(bxVolume.^2 + byVolume.^2 + bzVolume.^2);
bxVolume = bxVolume ./ max(fieldMagnitude, eps);
byVolume = byVolume ./ max(fieldMagnitude, eps);
bzVolume = bzVolume ./ max(fieldMagnitude, eps);
[xVolume, yVolume, zVolume] = ...
    meshgrid(sampleAxis, sampleAxis, belowWaterPlanes);
seedValues = -12:6:12;
[seedX, seedY] = meshgrid(seedValues, seedValues);
seedZ = -12 * ones(size(seedX));
streamVertices = stream3(xVolume, yVolume, zVolume, ...
    bxVolume, byVolume, bzVolume, seedX(:), seedY(:), seedZ(:));
if isempty(streamVertices) || all(cellfun(@isempty, streamVertices))
    error('No proxy streamlines were generated from the sampled planes.');
end

fig = figure('Visible', 'off', 'Color', 'w');
set(fig, 'InvertHardcopy', 'off');
streamline(streamVertices);
hold on;
[hullX, hullY, hullZ] = ellipsoid(0, 0, 0, 16, 2.5, 2.5, 36);
surf(hullX, hullY, hullZ, 'FaceColor', [0.55 0.62 0.70], ...
    'FaceAlpha', 0.25, 'EdgeColor', 'none');
hold off;
axis equal;
xlim([-40 40]);
ylim([-40 40]);
zlim([-32 5]);
grid on;
style_axes(gca);
xlabel('x (m)', 'Color', 'k');
ylabel('y (m)', 'Color', 'k');
zlabel('z (m)', 'Color', 'k');
title('Simulated proxy reduced-field streamlines (interpolated sample planes)', ...
    'Color', 'k');
view(38, 24);
save_figure(fig, figureDir, [figurePrefix, '_reduced_field_streamlines']);

mu0 = 4 * pi * 1e-7;
potential_A = zeros(size(bxMain));
potential_A(:, 1) = -cumtrapz(sampleAxis(:), byMain(:, 1) / mu0);
for column = 2:numel(sampleAxis)
    potential_A(:, column) = potential_A(:, column - 1) - ...
        0.5 * (bxMain(:, column - 1) + bxMain(:, column)) * ...
        (sampleAxis(column) - sampleAxis(column - 1)) / mu0;
end
potential_A = potential_A - mean(potential_A(:));

fig = figure('Visible', 'off', 'Color', 'w');
set(fig, 'InvertHardcopy', 'off');
contourf(sampleAxis, sampleAxis, potential_A, 30, 'LineColor', 'none');
set(gca, 'YDir', 'normal');
axis equal tight;
colormap(turbo);
style_axes(gca);
colorbarHandle = colorbar;
colorbarHandle.Color = 'k';
xlabel('x (m)', 'Color', 'k');
ylabel('y (m)', 'Color', 'k');
title('Simulated proxy path-integrated reduced magnetic scalar potential, z = -15 m', ...
    'Color', 'k');
save_figure(fig, figureDir, [figurePrefix, '_scalar_potential_z-15']);

surfacePath = fullfile(dataDir, [filePrefix, '_surface_case1.csv']);
if isfile(surfacePath)
    surface = readtable(surfacePath);
    if ~all(ismember({'x_m', 'y_m', 'z_m', 'Btangent_T'}, ...
            surface.Properties.VariableNames)) || ...
            any(~isfinite(surface{:, {'x_m', 'y_m', 'z_m', 'Btangent_T'}}), ...
            'all')
        error('Invalid proxy hull-surface field table: %s', surfacePath);
    end
    fig = figure('Visible', 'off', 'Color', 'w');
    scatter3(surface.x_m, surface.y_m, surface.z_m, 18, ...
        1e9 * surface.Btangent_T, 'filled');
    axis equal;
    grid on;
    style_axes(gca);
    colormap(turbo);
    colorbarHandle = colorbar;
    colorbarHandle.Color = 'k';
    colorbarHandle.Label.String = '|B_{tangent}| (nT)';
    xlabel('x (m)', 'Color', 'k');
    ylabel('y (m)', 'Color', 'k');
    zlabel('z (m)', 'Color', 'k');
    title('Proxy hull surface tangential reduced-field magnitude', ...
        'Color', 'k');
    view(38, 24);
    exportgraphics(fig, fullfile(figureDir, ...
        [figurePrefix, '_hull_surface_tangent.png']), 'Resolution', 300);
    close(fig);
end
end

function [bx, by, bz] = read_proxy_plane(dataDir, filePrefix, zPlane)
inputPath = fullfile(dataDir, ...
    sprintf('%s_case1_z%+d.csv', filePrefix, zPlane));
if ~isfile(inputPath)
    error('Missing proxy plane: %s', inputPath);
end
values = readmatrix(inputPath, 'NumHeaderLines', 1);
if ~isequal(size(values), [1681, 6]) || any(~isfinite(values(:)))
    error('Invalid proxy plane data in %s.', inputPath);
end
bx = reshape(values(:, 4), 41, 41);
by = reshape(values(:, 5), 41, 41);
bz = reshape(values(:, 6), 41, 41);
end

function save_figure(fig, figureDir, name)
exportgraphics(fig, fullfile(figureDir, [name, '.png']), ...
    'Resolution', 300);
exportgraphics(fig, fullfile(figureDir, [name, '.pdf']), ...
    'ContentType', 'vector');
close(fig);
end

function style_axes(ax)
set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'ZColor', 'k', ...
    'FontSize', 11, 'LineWidth', 0.8);
end
