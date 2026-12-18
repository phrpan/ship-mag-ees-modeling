function results = compare_proxy_boundary_correction(legacyDir, correctedDir)
%COMPARE_PROXY_BOUNDARY_CORRECTION Compare old and corrected proxy exports.
% The comparison combines the air-box expansion and boundary-selection fix;
% it does not isolate either change as a causal contribution.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
if nargin < 1 || isempty(legacyDir)
    legacyDir = fullfile(scriptDir, 'proxy_exports');
end
if nargin < 2 || isempty(correctedDir)
    correctedDir = fullfile(repoRoot, 'data');
end
planesZ = [-15, -10, -20, -30, 15];
caseCount = 3;
caseId = zeros(caseCount * numel(planesZ), 1);
planeZ_m = zeros(size(caseId));
oldMean_nT = zeros(numel(caseId), 3);
correctedMean_nT = zeros(numel(caseId), 3);
meanShift_nT = zeros(numel(caseId), 3);
fieldShiftRms_nT = zeros(size(caseId));
expectedHeader = 'x_m,y_m,z_m,Bx_T,By_T,Bz_T';
rowIndex = 0;

for currentCase = 1:caseCount
    for zPlane = planesZ
        rowIndex = rowIndex + 1;
        zTag = sprintf('%+d', zPlane);
        legacyPath = fullfile(legacyDir, ...
            sprintf('proxy_sub_case%d_z%s.csv', currentCase, zTag));
        correctedPath = fullfile(correctedDir, ...
            sprintf('sub_case%d_z%s.csv', currentCase, zTag));
        oldValues = read_standard_csv(legacyPath, expectedHeader);
        newValues = read_standard_csv(correctedPath, expectedHeader);
        if ~isequal(size(oldValues), [1681, 6]) || ...
                ~isequal(size(newValues), [1681, 6]) || ...
                any(~isfinite(oldValues(:))) || any(~isfinite(newValues(:)))
            error('Expected two finite 1681-row standard files for case %d, z=%d.', ...
                currentCase, zPlane);
        end
        if max(abs(oldValues(:, 1:3) - newValues(:, 1:3)), [], 'all') > 1e-10
            error('Legacy and corrected coordinates differ for case %d, z=%d.', ...
                currentCase, zPlane);
        end
        deltaField = newValues(:, 4:6) - oldValues(:, 4:6);
        caseId(rowIndex) = currentCase;
        planeZ_m(rowIndex) = zPlane;
        oldMean_nT(rowIndex, :) = mean(oldValues(:, 4:6), 1) * 1e9;
        correctedMean_nT(rowIndex, :) = mean(newValues(:, 4:6), 1) * 1e9;
        meanShift_nT(rowIndex, :) = mean(deltaField, 1) * 1e9;
        fieldShiftRms_nT(rowIndex) = ...
            sqrt(mean(sum(deltaField .^ 2, 2))) * 1e9;
    end
end

results = table(caseId, planeZ_m, ...
    oldMean_nT(:, 1), correctedMean_nT(:, 1), meanShift_nT(:, 1), ...
    oldMean_nT(:, 2), correctedMean_nT(:, 2), meanShift_nT(:, 2), ...
    oldMean_nT(:, 3), correctedMean_nT(:, 3), meanShift_nT(:, 3), ...
    fieldShiftRms_nT, 'VariableNames', ...
    {'CaseId', 'PlaneZ_m', ...
    'LegacyMeanBx_nT', 'CorrectedMeanBx_nT', 'MeanShiftBx_nT', ...
    'LegacyMeanBy_nT', 'CorrectedMeanBy_nT', 'MeanShiftBy_nT', ...
    'LegacyMeanBz_nT', 'CorrectedMeanBz_nT', 'MeanShiftBz_nT', ...
    'FieldShiftRms_nT'});
writetable(results, fullfile(scriptDir, ...
    'boundary_correction_comparison.csv'));
disp(results);
end

function values = read_standard_csv(filePath, expectedHeader)
if ~isfile(filePath)
    error('Missing proxy CSV: %s', filePath);
end
fileId = fopen(filePath, 'r');
if fileId < 0
    error('Could not open proxy CSV: %s', filePath);
end
fileCleanup = onCleanup(@() fclose(fileId)); %#ok<NASGU>
header = fgetl(fileId);
clear fileCleanup;
if ~strcmp(header, expectedHeader)
    error('Unexpected CSV header in %s: %s', filePath, header);
end
values = readmatrix(filePath, 'NumHeaderLines', 1);
end
