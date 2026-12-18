function results = validate_simulated_dataset(dataDir)
%VALIDATE_SIMULATED_DATASET Check the 15 standard six-column proxy CSVs.

if nargin < 1 || isempty(dataDir)
    scriptDir = fileparts(mfilename('fullpath'));
    repoRoot = fileparts(fileparts(scriptDir));
    dataDir = fullfile(repoRoot, 'data');
end
expectedHeader = 'x_m,y_m,z_m,Bx_T,By_T,Bz_T';
planesZ = [-30, -20, -15, -10, 15];
caseCount = 3;
xAxis = -40:2:40;
[xGrid, yGrid] = meshgrid(xAxis, xAxis);
expectedXY = [xGrid(:), yGrid(:)];
mu0 = 4 * pi * 1e-7;
caseId = zeros(caseCount, 1);
maxAbsBT = zeros(caseCount, 1);
maxFieldNormT = zeros(caseCount, 1);
divergenceRmsScaled = zeros(caseCount, 1);
dipoleHeldoutRRE = zeros(caseCount, 1);
symmetryRRE = nan(caseCount, 1);

for currentCase = 1:caseCount
    fields = zeros(41, 41, 3, numel(planesZ));
    caseId(currentCase) = currentCase;
    for planeIndex = 1:numel(planesZ)
        zPlane = planesZ(planeIndex);
        filePath = fullfile(dataDir, ...
            sprintf('sub_case%d_z%+d.csv', currentCase, zPlane));
        if ~isfile(filePath)
            error('Missing standard dataset file: %s', filePath);
        end
        fileId = fopen(filePath, 'r');
        if fileId < 0
            error('Could not open dataset file: %s', filePath);
        end
        fileCleanup = onCleanup(@() fclose(fileId)); %#ok<NASGU>
        header = fgetl(fileId);
        clear fileCleanup;
        if ~strcmp(header, expectedHeader)
            error('Unexpected CSV header in %s: %s', filePath, header);
        end

        values = readmatrix(filePath, 'NumHeaderLines', 1);
        if ~isequal(size(values), [1681, 6]) || any(~isfinite(values(:)))
            error('Expected 1681 finite six-column rows in %s.', filePath);
        end
        if max(abs(values(:, 1:2) - expectedXY), [], 'all') > 1e-10
            error('Coordinates do not match the standard 2 m grid in %s.', filePath);
        end
        if max(abs(values(:, 3) - zPlane)) > 1e-10
            error('Unexpected z coordinate in %s.', filePath);
        end
        planeField = values(:, 4:6);
        maxAbsBT(currentCase) = max(maxAbsBT(currentCase), ...
            max(abs(planeField(:))));
        maxFieldNormT(currentCase) = max(maxFieldNormT(currentCase), ...
            max(vecnorm(planeField, 2, 2)));
        for component = 1:3
            fields(:, :, component, planeIndex) = ...
                reshape(planeField(:, component), 41, 41);
        end
    end
    if maxFieldNormT(currentCase) >= 1e-5
        error(['Disturbance field magnitude exceeded 10 microtesla in ' ...
            'case %d; check that the background field was not added.'], ...
            currentCase);
    end

    divValues = [];
    for planeIndex = 2:numel(planesZ)-1
        dBxdx = (fields(2:40, 3:41, 1, planeIndex) - ...
            fields(2:40, 1:39, 1, planeIndex)) / 4;
        dBydy = (fields(3:41, 2:40, 2, planeIndex) - ...
            fields(1:39, 2:40, 2, planeIndex)) / 4;
        zPrev = planesZ(planeIndex - 1);
        zNow = planesZ(planeIndex);
        zNext = planesZ(planeIndex + 1);
        hPrev = zNow - zPrev;
        hNext = zNext - zNow;
        dBzdz = -hNext / (hPrev * (hPrev + hNext)) .* ...
            fields(2:40, 2:40, 3, planeIndex - 1) + ...
            (hNext - hPrev) / (hPrev * hNext) .* ...
            fields(2:40, 2:40, 3, planeIndex) + ...
            hPrev / (hNext * (hPrev + hNext)) .* ...
            fields(2:40, 2:40, 3, planeIndex + 1);
        divValues = [divValues; dBxdx(:) + dBydy(:) + dBzdz(:)]; %#ok<AGROW>
    end
    fieldScale = sqrt(mean(fields(:).^2));
    divergenceRmsScaled(currentCase) = ...
        sqrt(mean(divValues.^2)) * 2 / fieldScale;

    if currentCase == 1
        symmetryRRE(currentCase) = sqrt( ...
            norm(fields(:, :, 1, 3) + fliplr(fields(:, :, 1, 3)), 'fro')^2 + ...
            norm(fields(:, :, 2, 3) - fliplr(fields(:, :, 2, 3)), 'fro')^2 + ...
            norm(fields(:, :, 3, 3) - fliplr(fields(:, :, 3, 3)), 'fro')^2) / ...
            norm(reshape(fields(:, :, :, 3), [], 1));
    end

    fitPath = fullfile(dataDir, ...
        sprintf('sub_case%d_z-30.csv', currentCase));
    testPath = fullfile(dataDir, ...
        sprintf('sub_case%d_z+15.csv', currentCase));
    fitValues = readmatrix(fitPath, 'NumHeaderLines', 1);
    testValues = readmatrix(testPath, 'NumHeaderLines', 1);
    fitMask = vecnorm(fitValues(:, 1:3), 2, 2) >= 50;
    testMask = vecnorm(testValues(:, 1:3), 2, 2) >= 50;
    momentDesign = dipole_design(fitValues(fitMask, 1:3), mu0);
    fittedMoment = momentDesign \ reshape(fitValues(fitMask, 4:6).', [], 1);
    testDesign = dipole_design(testValues(testMask, 1:3), mu0);
    testTarget = reshape(testValues(testMask, 4:6).', [], 1);
    dipoleHeldoutRRE(currentCase) = ...
        norm(testDesign * fittedMoment - testTarget) / norm(testTarget);
end

surfacePath = fullfile(dataDir, 'sub_surface_case1.csv');
if isfile(surfacePath)
    surface = readtable(surfacePath);
    requiredSurfaceColumns = ...
        {'x_m', 'y_m', 'z_m', 'Bx_T', 'By_T', 'Bz_T', 'Btangent_T'};
    if ~all(ismember(requiredSurfaceColumns, ...
            surface.Properties.VariableNames)) || ...
            any(~isfinite(surface{:, requiredSurfaceColumns}), 'all')
        error('Proxy hull surface table has missing columns or invalid values.');
    end
    totalSurfaceMagnitude = vecnorm(surface{:, {'Bx_T', 'By_T', 'Bz_T'}}, 2, 2);
    if any(surface.Btangent_T < 0) || ...
            any(surface.Btangent_T > totalSurfaceMagnitude .* (1 + 1e-8))
        error('Invalid tangential field magnitude in proxy hull surface table.');
    end
end

results = table(caseId, maxAbsBT, maxFieldNormT, divergenceRmsScaled, ...
    symmetryRRE, dipoleHeldoutRRE, 'VariableNames', ...
    {'CaseId', 'MaxAbsComponent_T', 'MaxVectorNorm_T', ...
    'CoarseGridDivergenceRmsScaled', 'Case1XMirrorSymmetryRRE', ...
    'DipoleHeldoutPlaneRRE'});
writetable(results, fullfile(dataDir, 'validation_metrics.csv'));
fprintf('All 15 files passed schema, finite-value, and standard-grid checks.\n');
disp(results);
end

function design = dipole_design(coordinates, mu0)
pointCount = size(coordinates, 1);
design = zeros(3 * pointCount, 3);
for pointIndex = 1:pointCount
    r = coordinates(pointIndex, :).';
    radius = norm(r);
    if radius == 0
        error('Dipole validation cannot evaluate the source origin.');
    end
    block = mu0 / (4 * pi) * ...
        (3 * (r * r.') / radius^5 - eye(3) / radius^3);
    rowRange = 3 * pointIndex - 2:3 * pointIndex;
    design(rowRange, :) = block;
end
end
