function results = run_proxy_mesh_convergence(comsolRoot)
%RUN_PROXY_MESH_CONVERGENCE Measure four mesh levels for the proxy geometry.

if nargin < 1
    comsolRoot = getenv('COMSOL_ROOT');
end
if isempty(comsolRoot) || ~isfolder(fullfile(comsolRoot, 'mli'))
    error('Pass the COMSOL installation root or set COMSOL_ROOT.');
end

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(fullfile(comsolRoot, 'mli'));
addpath(fullfile(repoRoot, 'src', 'exp1_baseline_ees'));

[port, ~] = mphstartcomsolmphserver('comsolpath', comsolRoot, ...
    'np', 4, 'silent', 'on');
mphstart(port);
import com.comsol.model.util.*
serverCleanup = onCleanup(@disconnect_comsol_server); %#ok<NASGU>

meshSettings = [8, 6, 4, 2, 1];
dofCount = zeros(numel(meshSettings), 1);
solveTimeSec = zeros(numel(meshSettings), 1);
featureField = zeros(numel(meshSettings), 3);
planeRelativeChangePct = nan(numel(meshSettings), 1);
featureRelativeChangePct = nan(numel(meshSettings), 1);
previousPlaneField = [];
previousFeatureField = [];
xGrid = -40:2:40;
[xGrid, yGrid] = meshgrid(xGrid, xGrid);
planeCoords = [xGrid(:)'; yGrid(:)'; -15 * ones(1, numel(xGrid))];
reducedFieldExpressions = {'mu0_const*mfnc.redHx', ...
    'mu0_const*mfnc.redHy', 'mu0_const*mfnc.redHz'};

for index = 1:numel(meshSettings)
    meshSize = meshSettings(index);
    [model, metrics] = build_submarine_reduced_field(1, meshSize, false);
    dofCount(index) = metrics.dofCount;
    solveTimeSec(index) = metrics.solveTimeSec;
    featureField(index, :) = metrics.featurePointB_T(:).';
    [bx, by, bz] = mphinterp(model, reducedFieldExpressions, ...
        'coord', planeCoords);
    planeField = [bx(:); by(:); bz(:)];
    if any(~isfinite(planeField))
        error('COMSOL returned non-finite fields on the z=-15 m plane.');
    end
    if ~isempty(previousPlaneField)
        planeRelativeChangePct(index) = ...
            100 * norm(planeField - previousPlaneField) / norm(planeField);
        featureRelativeChangePct(index) = ...
            100 * norm(metrics.featurePointB_T(:) - previousFeatureField) / ...
            norm(metrics.featurePointB_T);
    end
    previousPlaneField = planeField;
    previousFeatureField = metrics.featurePointB_T(:);
    ModelUtil.remove(sprintf('SubmarineReducedFieldCase1Mesh%d', meshSize));
end

results = table(meshSettings(:), dofCount, solveTimeSec, ...
    featureField(:, 1), featureField(:, 2), featureField(:, 3), ...
    vecnorm(featureField, 2, 2), featureRelativeChangePct, ...
    planeRelativeChangePct, ...
    'VariableNames', {'AutoMeshSize', 'DOFs', 'SolveTime_s', ...
    'Feature_Bx_T', 'Feature_By_T', 'Feature_Bz_T', 'Feature_Bnorm_T', ...
    'FeatureRelativeChange_pct', 'PlaneRelativeChange_pct'});
if results.FeatureRelativeChange_pct(end) >= 3 || ...
        results.PlaneRelativeChange_pct(end) >= 3
    error('The finest mesh did not meet the 3%% feature/plane convergence threshold.');
end
outputPath = fullfile(scriptDir, 'proxy_mesh_convergence.csv');
writetable(results, outputPath);
fprintf('Wrote proxy mesh-convergence results to %s\n', outputPath);
disp(results);
end

function disconnect_comsol_server()
import com.comsol.model.util.*
ModelUtil.disconnect;
end
