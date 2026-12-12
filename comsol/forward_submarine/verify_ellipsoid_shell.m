function results = verify_ellipsoid_shell()
%VERIFY_ELLIPSOID_SHELL Compare proxy results with a thin-shell dipole estimate.
% This is a far-field approximation, not the exact hollow-ellipsoid solution.

scriptDir = fileparts(mfilename('fullpath'));
dataDir = fullfile(scriptDir, 'proxy_exports');
planesZ = [-30, 15];
farRadiusMin = 40;
mu0 = 4 * pi * 1e-7;

a = 16;
b = 2.5;
c = 2.5;
shellThickness = 0.05;
mur = 700;
backgroundB_T = [0; 0; -5e-5];

eccentricity = sqrt(1 - (b / a)^2);
demagX = (1 - eccentricity^2) / (2 * eccentricity^3) * ...
    (log((1 + eccentricity) / (1 - eccentricity)) - 2 * eccentricity);
demagY = (1 - demagX) / 2;
demagFactors = [demagX; demagY; demagY];
shellVolume = (4 / 3) * pi * ...
    (a * b * c - (a - shellThickness) * (b - shellThickness) * ...
    (c - shellThickness));
chi = mur - 1;
magnetization = (chi ./ (1 + chi .* demagFactors)) .* ...
    (backgroundB_T / mu0);
dipoleMoment_Am2 = shellVolume * magnetization;

relativeError = zeros(numel(planesZ), 1);
farPointCount = zeros(numel(planesZ), 1);
for index = 1:numel(planesZ)
    inputPath = fullfile(dataDir, ...
        sprintf('proxy_sub_case1_z%+d.csv', planesZ(index)));
    if ~isfile(inputPath)
        error('Missing proxy input CSV: %s', inputPath);
    end
    values = readmatrix(inputPath, 'NumHeaderLines', 1);
    if size(values, 2) ~= 6 || any(~isfinite(values(:)))
        error('Invalid proxy CSV data in %s.', inputPath);
    end

    coordinates = values(:, 1:3);
    measuredB = values(:, 4:6);
    radius = sqrt(sum(coordinates.^2, 2));
    farMask = radius >= farRadiusMin;
    if ~any(farMask)
        error('No points at or beyond %.1f m in %s.', farRadiusMin, inputPath);
    end

    r = coordinates(farMask, :);
    rNorm = radius(farMask);
    rHat = r ./ rNorm;
    momentProjection = rHat * dipoleMoment_Am2;
    predictedB = mu0 / (4 * pi) * ...
        (3 * rHat .* momentProjection - dipoleMoment_Am2.') ./ rNorm.^3;
    measuredFarB = measuredB(farMask, :);
    relativeError(index) = norm(predictedB - measuredFarB, 'fro') / ...
        norm(measuredFarB, 'fro');
    farPointCount(index) = nnz(farMask);
end

results = table(planesZ(:), farRadiusMin * ones(numel(planesZ), 1), ...
    farPointCount, relativeError, ...
    dipoleMoment_Am2(1) * ones(numel(planesZ), 1), ...
    dipoleMoment_Am2(2) * ones(numel(planesZ), 1), ...
    dipoleMoment_Am2(3) * ones(numel(planesZ), 1), ...
    'VariableNames', {'PlaneZ_m', 'FarRadiusMin_m', ...
    'FarPointCount', 'RelativeError', 'DipoleMomentX_Am2', ...
    'DipoleMomentY_Am2', 'DipoleMomentZ_Am2'});

outputPath = fullfile(scriptDir, 'proxy_ellipsoid_check.csv');
writetable(results, outputPath);
fprintf(['Wrote proxy-only thin-shell dipole comparison to %s. ' ...
    'This is not an official hollow-ellipsoid validation.\n'], outputPath);
disp(results);
end
