function results = run_proxy_mesh_convergence(comsolRoot)
%RUN_PROXY_MESH_CONVERGENCE Measure four mesh levels for the proxy geometry.

if nargin < 1
    comsolRoot = getenv('COMSOL_ROOT');
end
if isempty(comsolRoot) || ~isfolder(fullfile(comsolRoot, 'mli'))
    error('Pass the COMSOL installation root or set COMSOL_ROOT.');
end

scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(comsolRoot, 'mli'));
addpath(scriptDir);

[port, ~] = mphstartcomsolmphserver('comsolpath', comsolRoot, ...
    'np', 4, 'silent', 'on', 'timeout', 120, 'hide', 'on');
mphstart(port);
import com.comsol.model.util.*
serverCleanup = onCleanup(@disconnect_comsol_server); %#ok<NASGU>

meshProfiles = [6, 5, 4, 3, 2, 1];
dofCount = zeros(numel(meshProfiles), 1);
solveTimeSec = zeros(numel(meshProfiles), 1);
featureField = zeros(numel(meshProfiles), 3);
planeRelativeChangePct = nan(numel(meshProfiles), 1);
featureRelativeChangePct = nan(numel(meshProfiles), 1);
coreMaxSize_m = zeros(numel(meshProfiles), 1);
bodyBoundaryMaxSize_m = zeros(numel(meshProfiles), 1);
middleMaxSize_m = zeros(numel(meshProfiles), 1);
farMaxSize_m = zeros(numel(meshProfiles), 1);
previousPlaneField = [];
previousFeatureField = [];
xGrid = -40:2:40;
[xGrid, yGrid] = meshgrid(xGrid, xGrid);
planeCoords = [xGrid(:)'; yGrid(:)'; -15 * ones(1, numel(xGrid))];
reducedFieldExpressions = {'mu0_const*mfnc.redHx', ...
    'mu0_const*mfnc.redHy', 'mu0_const*mfnc.redHz'};

for index = 1:numel(meshProfiles)
    meshProfile = meshProfiles(index);
    [model, metrics] = build_submarine_reduced_field(1, meshProfile, false);
    dofCount(index) = metrics.dofCount;
    solveTimeSec(index) = metrics.solveTimeSec;
    coreMaxSize_m(index) = metrics.coreMaxSize_m;
    bodyBoundaryMaxSize_m(index) = metrics.bodyBoundaryMaxSize_m;
    middleMaxSize_m(index) = metrics.middleMaxSize_m;
    farMaxSize_m(index) = metrics.farMaxSize_m;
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
    ModelUtil.remove(sprintf( ...
        'SubmarineReducedFieldCase1'));
end

results = table(meshProfiles(:), coreMaxSize_m, bodyBoundaryMaxSize_m, ...
    middleMaxSize_m, farMaxSize_m, dofCount, solveTimeSec, ...
    featureField(:, 1), featureField(:, 2), featureField(:, 3), ...
    vecnorm(featureField, 2, 2), featureRelativeChangePct, ...
    planeRelativeChangePct, ...
    'VariableNames', {'MeshProfile', 'CoreMaxSize_m', ...
    'HullBoundaryMaxSize_m', 'MiddleMaxSize_m', 'FarMaxSize_m', ...
    'DOFs', 'SolveTime_s', ...
    'Feature_Bx_T', 'Feature_By_T', 'Feature_Bz_T', 'Feature_Bnorm_T', ...
    'FeatureRelativeChange_pct', 'PlaneRelativeChange_pct'});
outputPath = fullfile(scriptDir, 'proxy_mesh_convergence.csv');
writetable(results, outputPath);
disp(results);
fprintf('Wrote proxy mesh-convergence results to %s\n', outputPath);
if results.FeatureRelativeChange_pct(end) >= 3 || ...
        results.PlaneRelativeChange_pct(end) >= 3
    error(['The finest local mesh did not meet the 3%% feature/plane ' ...
        'convergence threshold (feature %.3f%%, plane %.3f%%).'], ...
        results.FeatureRelativeChange_pct(end), ...
        results.PlaneRelativeChange_pct(end));
end
end

function disconnect_comsol_server()
import com.comsol.model.util.*
ModelUtil.disconnect;
end
