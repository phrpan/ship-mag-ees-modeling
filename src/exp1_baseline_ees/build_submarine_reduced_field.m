function [model, solveMetrics] = build_submarine_reduced_field( ...
    caseId, meshSize, exportPlanes, exportDir, filePrefix)
%BUILD_SUBMARINE_REDUCED_FIELD 创建简化潜艇约化场模型。
% 本模型为自建几何近似，不等同于 COMSOL 官方 BeTSSi 潜艇几何。

import com.comsol.model.*
import com.comsol.model.util.*

if nargin < 1
    caseId = 1;
end
if nargin < 2
    meshSize = 4;
end
if nargin < 3
    exportPlanes = true;
end
if nargin < 4 || isempty(exportDir)
    exportDir = '';
end
if nargin < 5 || isempty(filePrefix)
    filePrefix = 'proxy_sub';
end
validateattributes(caseId, {'numeric'}, {'scalar', 'integer', '>=', 1, '<=', 3});
validateattributes(meshSize, {'numeric'}, {'scalar', 'integer', '>=', 1, '<=', 9});
validateattributes(exportPlanes, {'logical'}, {'scalar'});
if ~(ischar(filePrefix) || (isstring(filePrefix) && isscalar(filePrefix)))
    error('filePrefix must be a character vector or scalar string.');
end
filePrefix = char(filePrefix);

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
if isempty(exportDir)
    outputDir = fullfile(repoRoot, 'comsol', 'forward_submarine', 'proxy_exports');
else
    outputDir = char(exportDir);
end
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

modelTag = sprintf('SubmarineReducedFieldCase%dMesh%d', caseId, meshSize);
model = ModelUtil.create(modelTag);
model.label(sprintf('Simplified submarine reduced-field case %d', caseId));
model.modelPath(pwd);

% === 1. 参数设置 ===
model.param.set('L_hull', '32[m]', 'Hull length');
model.param.set('R_hull', '2.5[m]', 'Main hull radius');
model.param.set('d_shell', '0.05[m]', 'Equivalent shell thickness');
model.param.set('mur_shell', '700', 'Shell relative permeability');
backgroundCases = [0, 0, -5.0e-5; ...
    2.8e-5, 0, -2.3e-5; ...
    2.5e-5, 1.5e-5, -3.5e-5];
model.param.set('Bext_x', sprintf('%.17g[T]', backgroundCases(caseId, 1)), ...
    'Background flux density x');
model.param.set('Bext_y', sprintf('%.17g[T]', backgroundCases(caseId, 2)), ...
    'Background flux density y');
model.param.set('Bext_z', sprintf('%.17g[T]', backgroundCases(caseId, 3)), ...
    'Background flux density z');
model.param.set('Hext_x', 'Bext_x/mu0_const', 'Background field Hx');
model.param.set('Hext_y', 'Bext_y/mu0_const', 'Background field Hy');
model.param.set('Hext_z', 'Bext_z/mu0_const', 'Background field Hz');

% === 2. 几何构建 ===
model.component.create('comp1', true);
model.component('comp1').geom.create('geom1', 3);
model.component('comp1').geom('geom1').lengthUnit('m');

% 空气域
model.component('comp1').geom('geom1').create('airbox', 'Block');
model.component('comp1').geom('geom1').feature('airbox').set('size', {'120[m]', '100[m]', '100[m]'});
model.component('comp1').geom('geom1').feature('airbox').set('pos', {'-60[m]', '-50[m]', '-50[m]'});

% 简化主壳：32 m 长、2.5 m 半径的椭球；围壳是与主壳相交的简化块体。
model.component('comp1').geom('geom1').create('hull', 'Ellipsoid');
model.component('comp1').geom('geom1').feature('hull').set('semiaxes', {'L_hull/2', 'R_hull', 'R_hull'});
model.component('comp1').geom('geom1').feature('hull').set('pos', {'0[m]', '0[m]', '0[m]'});

model.component('comp1').geom('geom1').create('sail', 'Block');
model.component('comp1').geom('geom1').feature('sail').set('size', ...
    {'4[m]', '1.6[m]', '2[m]'});
model.component('comp1').geom('geom1').feature('sail').set('pos', ...
    {'-2[m]', '-0.8[m]', '2.2[m]'});

model.component('comp1').geom('geom1').create('hullUnion', 'Union');
model.component('comp1').geom('geom1').feature('hullUnion').selection('input').set({'hull', 'sail'});
model.component('comp1').geom('geom1').feature('hullUnion').set('intbnd', 'off');

model.component('comp1').geom('geom1').create('airdomain', 'Difference');
model.component('comp1').geom('geom1').feature('airdomain').selection('input').set({'airbox'});
model.component('comp1').geom('geom1').feature('airdomain').selection('input2').set({'hullUnion'});
model.component('comp1').geom('geom1').feature('airdomain').set('keepsubtract', 'on');
model.component('comp1').geom('geom1').run();

% === 3. 物理场与边界条件 ===
model.component('comp1').physics.create('mfnc', 'MagnetostaticsNoCurrents', 'geom1');

% 设置约化场与背景磁场
model.component('comp1').physics('mfnc').prop('BackgroundField').set('SolveFor', 'ReducedField');
model.component('comp1').physics('mfnc').prop('BackgroundField').set('Hb', {'Hext_x', 'Hext_y', 'Hext_z'});

% 外空气盒边界施加背景场匹配条件。
model.component('comp1').physics('mfnc').create('emfd1', 'ExternalMagneticFluxDensity', 2);
model.component('comp1').physics('mfnc').feature('emfd1').selection().all();

% 添加零磁标势参考点（解决多物理场编译报错的关键）
model.component('comp1').physics('mfnc').create('zmsp1', 'ZeroMagneticScalarPotential', 0);
referencePoint = mphselectcoords(model, 'geom1', [60, 50, 50], 'point', 'radius', 0.1);
if isempty(referencePoint)
    error('Could not locate the air-box corner for the scalar-potential reference.');
end
model.component('comp1').physics('mfnc').feature('zmsp1').selection().set(referencePoint(1));

% 只选择艇体外表面；不将磁屏蔽错误施加到空气盒边界。
hullBoundaries = mphselectbox(model, 'geom1', ...
    [-16.1, 16.1; -2.6, 2.6; -2.6, 4.3], 'boundary');
if isempty(hullBoundaries)
    error('Could not locate submarine hull boundaries for magnetic shielding.');
end
model.component('comp1').physics('mfnc').create('shield1', 'MagneticShielding', 2);
model.component('comp1').physics('mfnc').feature('shield1').set('ds', 'd_shell');
model.component('comp1').physics('mfnc').feature('shield1').set('mur_mat', 'userdef');
model.component('comp1').physics('mfnc').feature('shield1').set('mur', 'mur_shell');
model.component('comp1').physics('mfnc').feature('shield1').selection().set(hullBoundaries);

% 变量定义（扰动场）
model.component('comp1').variable.create('var1');
model.component('comp1').variable('var1').set('Bx_disturbance', 'mu0_const*mfnc.redHx');
model.component('comp1').variable('var1').set('By_disturbance', 'mu0_const*mfnc.redHy');
model.component('comp1').variable('var1').set('Bz_disturbance', 'mu0_const*mfnc.redHz');

% === 4. 网格与研究计算 ===
model.component('comp1').mesh.create('mesh1');
model.component('comp1').mesh('mesh1').autoMeshSize(meshSize);
model.component('comp1').mesh('mesh1').run();

model.study.create('std1');
model.study('std1').create('stat', 'Stationary');
solveTimer = tic;
model.study('std1').run();
solveMetrics.solveTimeSec = toc(solveTimer);
solutionInfo = mphsolinfo(model);
if ~isfield(solutionInfo, 'size') || isempty(solutionInfo.size)
    error('COMSOL did not return the solution vector size.');
end
solveMetrics.dofCount = prod(double(solutionInfo.size));
[bx, by, bz] = mphinterp(model, ...
    {'mu0_const*mfnc.redHx', 'mu0_const*mfnc.redHy', ...
    'mu0_const*mfnc.redHz'}, 'coord', [0; 0; -15]);
solveMetrics.featurePointB_T = [bx(1); by(1); bz(1)];
if any(~isfinite(solveMetrics.featurePointB_T))
    error('COMSOL returned a non-finite reduced field at (0,0,-15 m).');
end
solveMetrics.divergenceRelativeRms = estimate_divergence(model);
if exportPlanes
    export_proxy_planes(model, caseId, outputDir, filePrefix);
    if caseId == 1
        export_proxy_hull_surface(model, outputDir, filePrefix);
    end
end

fprintf('\nCase %d, mesh size %d: %d DOFs, solved in %.3f s.\n', ...
    caseId, meshSize, solveMetrics.dofCount, solveMetrics.solveTimeSec);
fprintf('Hull boundary entities: %d.\n', numel(hullBoundaries));
fprintf('Local scaled divergence RMS: %.4g.\n', ...
    solveMetrics.divergenceRelativeRms);
fprintf('This is a simplified proxy geometry, not the official submarine model.\n');
end

function scaledRms = estimate_divergence(model)
mu0ReducedField = {'mu0_const*mfnc.redHx', ...
    'mu0_const*mfnc.redHy', 'mu0_const*mfnc.redHz'};
samplePoints = [0, 0, -15; 10, 0, -15; 0, 10, -15; 0, 0, -30].';
stepSize = 0.1;
scaledDivergence = zeros(1, size(samplePoints, 2));
for pointIndex = 1:size(samplePoints, 2)
    point = samplePoints(:, pointIndex);
    offsets = stepSize * [ ...
        0, 1, -1, 0, 0, 0, 0; ...
        0, 0, 0, 1, -1, 0, 0; ...
        0, 0, 0, 0, 0, 1, -1];
    [bx, by, bz] = mphinterp(model, mu0ReducedField, ...
        'coord', point + offsets);
    samples = [bx; by; bz];
    if any(~isfinite(samples(:)))
        error('COMSOL returned non-finite values in the divergence check.');
    end
    divergence = (samples(1, 2) - samples(1, 3) + ...
        samples(2, 4) - samples(2, 5) + ...
        samples(3, 6) - samples(3, 7)) / (2 * stepSize);
    fieldMagnitude = norm(samples(:, 1));
    if fieldMagnitude <= eps
        error('Cannot scale divergence by a zero field magnitude.');
    end
    scaledDivergence(pointIndex) = 2 * abs(divergence) / fieldMagnitude;
end
scaledRms = sqrt(mean(scaledDivergence .^ 2));
end

function export_proxy_planes(model, caseId, outputDir, filePrefix)
mu0ReducedField = {'mu0_const*mfnc.redHx', ...
    'mu0_const*mfnc.redHy', 'mu0_const*mfnc.redHz'};
planesZ = [-15, -10, -20, -30, 15];
[xGrid, yGrid] = meshgrid(-40:2:40, -40:2:40);

for planeIndex = 1:numel(planesZ)
    zPlane = planesZ(planeIndex);
    coords = [xGrid(:)'; yGrid(:)'; zPlane * ones(1, numel(xGrid))];
    [bx, by, bz] = mphinterp(model, mu0ReducedField, 'coord', coords);
    field = [bx; by; bz];
    if ~isequal(size(field), [3, numel(xGrid)]) || any(~isfinite(field(:)))
        error('COMSOL returned invalid reduced-field samples on z = %g m.', zPlane);
    end

    filePath = fullfile(outputDir, ...
        sprintf('%s_case%d_z%+d.csv', filePrefix, caseId, zPlane));
    fileId = fopen(filePath, 'w');
    if fileId < 0
        error('Could not open proxy CSV for writing: %s', filePath);
    end
    fileCleanup = onCleanup(@() fclose(fileId)); %#ok<NASGU>
    fprintf(fileId, 'x_m,y_m,z_m,Bx_T,By_T,Bz_T\n');
    fprintf(fileId, '%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n', ...
        [xGrid(:)'; yGrid(:)'; zPlane * ones(1, numel(xGrid)); field]);
    clear fileCleanup;
    fprintf('Wrote %s (%d points).\n', filePath, numel(xGrid));
end
end

function export_proxy_hull_surface(model, outputDir, filePrefix)
theta = linspace(0, pi, 31);
phi = linspace(0, 2 * pi, 64);
[phiGrid, thetaGrid] = meshgrid(phi, theta);
x = 16 * cos(thetaGrid);
y = 2.5 * sin(thetaGrid) .* cos(phiGrid);
z = 2.5 * sin(thetaGrid) .* sin(phiGrid);
coveredBySail = x >= -2 & x <= 2 & y >= -0.8 & y <= 0.8 & ...
    z >= 2.2 & z <= 4.2;
x(coveredBySail) = NaN;
y(coveredBySail) = NaN;
z(coveredBySail) = NaN;
valid = isfinite(x(:)) & isfinite(y(:)) & isfinite(z(:));
coordinates = [x(valid).'; y(valid).'; z(valid).'];
[bx, by, bz] = mphinterp(model, ...
    {'mu0_const*mfnc.redHx', 'mu0_const*mfnc.redHy', ...
    'mu0_const*mfnc.redHz'}, 'coord', coordinates);
field = [bx(:), by(:), bz(:)];
if any(~isfinite(field(:)))
    error('COMSOL returned non-finite magnetic field on the proxy hull surface.');
end
normal = [coordinates(1, :).'/16^2, ...
    coordinates(2, :).'/2.5^2, coordinates(3, :).'/2.5^2];
normal = normal ./ vecnorm(normal, 2, 2);
tangentField = field - sum(field .* normal, 2) .* normal;
surfaceTable = table(coordinates(1, :).', coordinates(2, :).', ...
    coordinates(3, :).', field(:, 1), field(:, 2), field(:, 3), ...
    vecnorm(tangentField, 2, 2), 'VariableNames', ...
    {'x_m', 'y_m', 'z_m', 'Bx_T', 'By_T', 'Bz_T', 'Btangent_T'});
outputPath = fullfile(outputDir, ...
    sprintf('%s_surface_case1.csv', filePrefix));
writetable(surfaceTable, outputPath);
fprintf('Wrote %s (%d surface points).\n', outputPath, height(surfaceTable));
end