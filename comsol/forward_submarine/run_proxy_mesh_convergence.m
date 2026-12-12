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

meshSettings = [8, 6, 4, 2];
dofCount = zeros(numel(meshSettings), 1);
solveTimeSec = zeros(numel(meshSettings), 1);
featureField = zeros(numel(meshSettings), 3);
relativeChangePct = nan(numel(meshSettings), 1);
previousField = [];

for index = 1:numel(meshSettings)
    meshSize = meshSettings(index);
    [model, metrics] = build_submarine_reduced_field(1, meshSize, false);
    dofCount(index) = metrics.dofCount;
    solveTimer = tic;
    model.study('std1').run();
    solveTimeSec(index) = toc(solveTimer);
    featureField(index, :) = metrics.featurePointB_T(:).';
    if ~isempty(previousField)
        relativeChangePct(index) = ...
            100 * norm(metrics.featurePointB_T - previousField) / ...
            norm(metrics.featurePointB_T);
    end
    previousField = metrics.featurePointB_T;
    ModelUtil.remove(sprintf('SubmarineReducedFieldCase1Mesh%d', meshSize));
end

results = table(meshSettings(:), dofCount, solveTimeSec, ...
    featureField(:, 1), featureField(:, 2), featureField(:, 3), ...
    vecnorm(featureField, 2, 2), relativeChangePct, ...
    'VariableNames', {'AutoMeshSize', 'DOFs', 'SolveTime_s', ...
    'Bx_T', 'By_T', 'Bz_T', 'Bnorm_T', 'RelativeChange_pct'});
outputPath = fullfile(scriptDir, 'proxy_mesh_convergence.csv');
writetable(results, outputPath);
fprintf('Wrote proxy mesh-convergence results to %s\n', outputPath);
disp(results);
end

function disconnect_comsol_server()
import com.comsol.model.util.*
ModelUtil.disconnect;
end
