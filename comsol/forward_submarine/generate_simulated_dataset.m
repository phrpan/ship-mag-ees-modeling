function runResults = generate_simulated_dataset(comsolRoot, meshSize)
%GENERATE_SIMULATED_DATASET Generate the 15 standard proxy disturbance CSVs.
% These are reproducible COMSOL results for the simplified proxy geometry,
% not truth data from the official BeTSSi submarine geometry.

if nargin < 1
    comsolRoot = getenv('COMSOL_ROOT');
end
if nargin < 2
    meshSize = 1;
end
if isempty(comsolRoot) || ~isfolder(fullfile(comsolRoot, 'mli'))
    error('Pass the COMSOL installation root or set COMSOL_ROOT.');
end
validateattributes(meshSize, {'numeric'}, {'scalar', 'integer', '>=', 1, '<=', 9});

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
dataDir = fullfile(repoRoot, 'data');
if ~isfolder(dataDir)
    mkdir(dataDir);
end
addpath(fullfile(comsolRoot, 'mli'));
addpath(fullfile(repoRoot, 'src', 'exp1_baseline_ees'));

[port, ~] = mphstartcomsolmphserver('comsolpath', comsolRoot, ...
    'np', 4, 'silent', 'on');
mphstart(port);
import com.comsol.model.util.*
serverCleanup = onCleanup(@disconnect_comsol_server); %#ok<NASGU>

caseId = (1:3).';
dofCount = zeros(3, 1);
solveTimeSec = zeros(3, 1);
featureField_T = zeros(3, 3);
divergenceRelativeRms = zeros(3, 1);
for index = 1:numel(caseId)
    [~, metrics] = build_submarine_reduced_field( ...
        caseId(index), meshSize, true, dataDir, 'sub');
    if metrics.divergenceRelativeRms >= 0.1
        error(['Local scaled divergence RMS exceeded 10%% for case %d: ' ...
            '%.4g'], caseId(index), metrics.divergenceRelativeRms);
    end
    dofCount(index) = metrics.dofCount;
    solveTimeSec(index) = metrics.solveTimeSec;
    featureField_T(index, :) = metrics.featurePointB_T(:).';
    divergenceRelativeRms(index) = metrics.divergenceRelativeRms;
    ModelUtil.remove(sprintf( ...
        'SubmarineReducedFieldCase%dMesh%d', caseId(index), meshSize));
end

runResults = table(caseId, repmat(meshSize, 3, 1), dofCount, solveTimeSec, ...
    featureField_T(:, 1), featureField_T(:, 2), featureField_T(:, 3), ...
    divergenceRelativeRms, ...
    'VariableNames', {'CaseId', 'AutoMeshSize', 'DOFs', 'SolveTime_s', ...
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
