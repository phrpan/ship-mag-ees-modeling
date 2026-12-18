function results = verify_spherical_shell_reference(comsolRoot)
%VERIFY_SPHERICAL_SHELL_REFERENCE Compare COMSOL shell BC with exact sphere.
% This is an independent solver/physics check, not an ellipsoid geometry check.

if nargin < 1
    comsolRoot = getenv('COMSOL_ROOT');
end
if isempty(comsolRoot) || ~isfolder(fullfile(comsolRoot, 'mli'))
    error('Pass the COMSOL installation root or set COMSOL_ROOT.');
end

scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(comsolRoot, 'mli'));
addpath(scriptDir);
backgroundB_T = -5e-5;
mu0 = 4 * pi * 1e-7;
outerRadius_m = 2;
shellThickness_m = 0.05;
innerRadius_m = outerRadius_m - shellThickness_m;
shellMur = 700;
radius_m = [5; 8; 12];
directions = {'axis_z'; 'equator_x'};
pointCount = numel(radius_m) * numel(directions);
coordinates = zeros(3, pointCount);
directionName = strings(pointCount, 1);
sampleRadius = zeros(pointCount, 1);
pointIndex = 0;
for directionIndex = 1:numel(directions)
    for radiusIndex = 1:numel(radius_m)
        pointIndex = pointIndex + 1;
        sampleRadius(pointIndex) = radius_m(radiusIndex);
        directionName(pointIndex) = directions{directionIndex};
        if directionIndex == 1
            coordinates(:, pointIndex) = [0; 0; radius_m(radiusIndex)];
        else
            coordinates(:, pointIndex) = [radius_m(radiusIndex); 0; 0];
        end
    end
end

[port, ~] = mphstartcomsolmphserver('comsolpath', comsolRoot, ...
    'np', 4, 'silent', 'on', 'timeout', 120, 'hide', 'on');
mphstart(port);
import com.comsol.model.util.*
serverCleanup = onCleanup(@disconnect_comsol_server); %#ok<NASGU>
model = ModelUtil.create('SphericalShellReference');
model.label('Spherical shell analytical reference');
model.modelPath(pwd);
model.param.set('R_outer', sprintf('%.17g[m]', outerRadius_m));
model.param.set('d_shell', sprintf('%.17g[m]', shellThickness_m));
model.param.set('mur_shell', sprintf('%.17g', shellMur));
model.param.set('Bext_z', sprintf('%.17g[T]', backgroundB_T));
model.param.set('Hext_z', 'Bext_z/mu0_const');
model.component.create('comp1', true);
model.component('comp1').geom.create('geom1', 3);
model.component('comp1').geom('geom1').lengthUnit('m');
geom = model.component('comp1').geom('geom1');
geom.create('sphere', 'Sphere');
geom.feature('sphere').set('r', 'R_outer');
geom.feature('sphere').set('pos', {'0[m]', '0[m]', '0[m]'});
airSelections = add_proxy_air_domain(model, 'geom1', 'sphere', ...
    [-2.1, 2.1; -2.1, 2.1; -2.1, 2.1], ...
    [-15, 15; -15, 15; -15, 15]);

model.component('comp1').physics.create( ...
    'mfnc', 'MagnetostaticsNoCurrents', 'geom1');
physics = model.component('comp1').physics('mfnc');
physics.prop('BackgroundField').set('SolveFor', 'ReducedField');
physics.prop('BackgroundField').set('Hb', {'0', '0', 'Hext_z'});
physics.create('emfd1', 'ExternalMagneticFluxDensity', 2);
physics.feature('emfd1').selection().set(airSelections.outerBoundaries);
physics.create('zmsp1', 'ZeroMagneticScalarPotential', 0);
physics.feature('zmsp1').selection().set(airSelections.referencePoint(1));
physics.create('shield1', 'MagneticShielding', 2);
physics.feature('shield1').set('ds', 'd_shell');
physics.feature('shield1').set('mur_mat', 'userdef');
physics.feature('shield1').set('mur', 'mur_shell');
physics.feature('shield1').selection().set(airSelections.bodyBoundaries);

configure_proxy_mesh(model, 0, airSelections);
model.study.create('std1');
model.study('std1').create('stat', 'Stationary');
model.study('std1').run();

[bx, by, bz] = mphinterp(model, ...
    {'mu0_const*mfnc.redHx', 'mu0_const*mfnc.redHy', ...
    'mu0_const*mfnc.redHz'}, 'coord', coordinates);
comsolField = [bx(:), by(:), bz(:)];
analyticField = exact_shell_field(coordinates, backgroundB_T / mu0, ...
    mu0, innerRadius_m, outerRadius_m, shellMur);
relativeError = vecnorm(comsolField - analyticField, 2, 2) ./ ...
    vecnorm(analyticField, 2, 2);
results = table(directionName, sampleRadius, comsolField(:, 1), ...
    comsolField(:, 2), comsolField(:, 3), analyticField(:, 1), ...
    analyticField(:, 2), analyticField(:, 3), relativeError, ...
    'VariableNames', {'Direction', 'Radius_m', 'COMSOL_Bx_T', ...
    'COMSOL_By_T', 'COMSOL_Bz_T', 'Analytic_Bx_T', 'Analytic_By_T', ...
    'Analytic_Bz_T', 'RelativeError'});
writetable(results, fullfile(scriptDir, 'spherical_shell_analytic_check.csv'));
fprintf('Sphere shell analytical check maximum relative error: %.4f%%\n', ...
    100 * max(relativeError));
disp(results);
if any(~isfinite(relativeError)) || max(relativeError) >= 0.05
    error('Spherical-shell analytical relative error exceeded 5%%.');
end
ModelUtil.remove('SphericalShellReference');
end

function field = exact_shell_field(coordinates, H0, mu0, ...
    innerRadius, outerRadius, shellMur)
% Solve the exact l=1 scalar-potential boundary system for a concentric shell.
innerMatrix = [innerRadius, -innerRadius, -1 / innerRadius^2, 0; ...
    1, -shellMur, 2 * shellMur / innerRadius^3, 0];
outerMatrix = [0, outerRadius, 1 / outerRadius^2, -1 / outerRadius^2; ...
    0, -shellMur, 2 * shellMur / outerRadius^3, -2 / outerRadius^3];
systemMatrix = [innerMatrix; outerMatrix];
rightHandSide = [0; 0; -H0 * outerRadius; H0];
potentialCoefficients = systemMatrix \ rightHandSide;
dipoleCoefficient = potentialCoefficients(4);
radiusNorm = vecnorm(coordinates, 2, 1).';
moment = [0; 0; 4 * pi * dipoleCoefficient];
rHat = coordinates.' ./ radiusNorm;
projection = rHat * moment;
field = (mu0 / (4 * pi)) .* ...
    (3 .* rHat .* projection - moment.') ./ radiusNorm.^3;
end

function disconnect_comsol_server()
import com.comsol.model.util.*
ModelUtil.disconnect;
end
