function runResults = generate_simulated_dataset(comsolRoot, meshProfile)
%GENERATE_SIMULATED_DATASET Generate the 15 standard proxy disturbance CSVs.
% These are reproducible COMSOL results for the simplified proxy geometry,
% not truth data from the official BeTSSi submarine geometry.

if nargin < 1
    comsolRoot = getenv('COMSOL_ROOT');
end
if nargin < 2
    meshProfile = 1;
end
if isempty(comsolRoot) || ~isfolder(fullfile(comsolRoot, 'mli'))
    error('Pass the COMSOL installation root or set COMSOL_ROOT.');
end
validateattributes(meshProfile, {'numeric'}, ...
    {'scalar', 'integer', '>=', 1, '<=', 6});

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
dataDir = fullfile(repoRoot, 'data');
if ~isfolder(dataDir)
    mkdir(dataDir);
end
addpath(fullfile(comsolRoot, 'mli'));
addpath(scriptDir);

[port, ~] = mphstartcomsolmphserver('comsolpath', comsolRoot, ...
    'np', 4, 'silent', 'on', 'timeout', 120, 'hide', 'on');
mphstart(port);
import com.comsol.model.util.*
serverCleanup = onCleanup(@disconnect_comsol_server); %#ok<NASGU>

caseId = (1:3).';
dofCount = zeros(3, 1);
solveTimeSec = zeros(3, 1);
featureField_T = zeros(3, 3);
divergenceRelativeRms = zeros(3, 1);
coreMaxSize_m = zeros(3, 1);
bodyBoundaryMaxSize_m = zeros(3, 1);
middleMaxSize_m = zeros(3, 1);
farMaxSize_m = zeros(3, 1);
lightModelPath = fullfile(scriptDir, 'submarine_forward_review_light.mph');
for index = 1:numel(caseId)
    if index == 1
        savePath = lightModelPath;
    else
        savePath = '';
    end
    [~, metrics] = build_submarine_reduced_field( ...
        caseId(index), meshProfile, true, dataDir, 'sub', savePath);
    if metrics.divergenceRelativeRms >= 0.1
        error(['Local scaled divergence RMS exceeded 10%% for case %d: ' ...
            '%.4g'], caseId(index), metrics.divergenceRelativeRms);
    end
    dofCount(index) = metrics.dofCount;
    solveTimeSec(index) = metrics.solveTimeSec;
    featureField_T(index, :) = metrics.featurePointB_T(:).';
    divergenceRelativeRms(index) = metrics.divergenceRelativeRms;
    coreMaxSize_m(index) = metrics.coreMaxSize_m;
    bodyBoundaryMaxSize_m(index) = metrics.bodyBoundaryMaxSize_m;
    middleMaxSize_m(index) = metrics.middleMaxSize_m;
    farMaxSize_m(index) = metrics.farMaxSize_m;
    ModelUtil.remove(sprintf( ...
        'SubmarineReducedFieldCase%d', caseId(index)));
end

runResults = table(caseId, repmat(meshProfile, 3, 1), ...
    repmat(600, 3, 1), coreMaxSize_m, bodyBoundaryMaxSize_m, ...
    middleMaxSize_m, farMaxSize_m, dofCount, solveTimeSec, ...
    featureField_T(:, 1), featureField_T(:, 2), featureField_T(:, 3), ...
    divergenceRelativeRms, ...
    'VariableNames', {'CaseId', 'MeshProfile', 'AirboxEdgeLength_m', ...
    'CoreMaxSize_m', 'HullBoundaryMaxSize_m', 'MiddleMaxSize_m', ...
    'FarMaxSize_m', 'DOFs', 'SolveTime_s', ...
    'Feature_Bx_T', 'Feature_By_T', 'Feature_Bz_T', ...
    'LocalDivergenceScaledRms'});
writetable(runResults, fullfile(dataDir, 'generation_metrics.csv'));
fprintf('Generated all standard proxy datasets under %s\n', dataDir);
disp(runResults);
end

function disconnect_comsol_server()
import com.comsol.model.util.*
ModelUtil.disconnect;
end
