function selections = add_proxy_air_domain( ...
    model, geometry, bodyTag, bodyBounds, coreBounds)
%ADD_PROXY_AIR_DOMAIN Create nested air regions for local mesh control.
% The exterior air box is 600 m on each side. The two inner box interfaces
% split air into meshable domains without changing the physical material.

if nargin < 5 || isempty(coreBounds)
    coreBounds = [-45, 45; -45, 45; -35, 20];
end
if ~isequal(size(coreBounds), [3, 2]) || ...
        any(coreBounds(:, 1) >= coreBounds(:, 2)) || ...
        any(coreBounds(:, 1) < -75) || any(coreBounds(:, 2) > 75)
    error('coreBounds must be a nonempty 3-by-2 box inside the 150 m region.');
end

geom = model.component('comp1').geom(geometry);
add_block(geom, 'airbox', [600, 600, 600], [-300, -300, -300]);
add_block(geom, 'farCut', [150, 150, 150], [-75, -75, -75]);
add_block(geom, 'midAirBox', [150, 150, 150], [-75, -75, -75]);
coreSize_m = (coreBounds(:, 2) - coreBounds(:, 1)).';
corePosition_m = coreBounds(:, 1).';
add_block(geom, 'coreCut', coreSize_m, corePosition_m);
add_block(geom, 'coreAirBox', coreSize_m, corePosition_m);

geom.create('farAir', 'Difference');
geom.feature('farAir').selection('input').set({'airbox'});
geom.feature('farAir').selection('input2').set({'farCut'});

geom.create('midAir', 'Difference');
geom.feature('midAir').selection('input').set({'midAirBox'});
geom.feature('midAir').selection('input2').set({'coreCut'});

geom.create('coreAir', 'Difference');
geom.feature('coreAir').selection('input').set({'coreAirBox'});
geom.feature('coreAir').selection('input2').set({bodyTag});
geom.feature('coreAir').set('keepsubtract', 'on');

geom.create('airDomains', 'Union');
geom.feature('airDomains').selection('input').set( ...
    {'farAir', 'midAir', 'coreAir', bodyTag});
geom.feature('airDomains').set('intbnd', 'on');
geom.run();

middleBounds = [-75, 75; -75, 75; -75, 75];
airBounds = [-300, 300; -300, 300; -300, 300];
coreCandidates = mphselectbox(model, geometry, coreBounds, 'domain');
bodyDomains = mphselectbox(model, geometry, bodyBounds, 'domain');
selections.coreDomains = setdiff(coreCandidates, bodyDomains);
middleCandidates = mphselectbox(model, geometry, middleBounds, 'domain');
selections.middleDomains = setdiff( ...
    middleCandidates, [selections.coreDomains, bodyDomains]);
allCandidates = mphselectbox(model, geometry, airBounds, 'domain');
selections.farDomains = setdiff( ...
    allCandidates, [selections.middleDomains, selections.coreDomains, bodyDomains]);
selections.bodyDomains = bodyDomains;
selections.bodyBoundaries = mphselectbox( ...
    model, geometry, bodyBounds, 'boundary');
selections.coreBounds = coreBounds;
selections.airBoxLength_m = 600;

selections.outerBoundaries = [];
for axis = 1:3
    for signValue = [-1, 1]
        faceBox = airBounds;
        faceCoordinate = signValue * 300;
        faceBox(axis, :) = faceCoordinate + [-0.01, 0.01];
        selections.outerBoundaries = [selections.outerBoundaries, ...
            mphselectbox(model, geometry, faceBox, 'boundary')]; %#ok<AGROW>
    end
end
selections.outerBoundaries = unique(selections.outerBoundaries);
selections.referencePoint = mphselectcoords( ...
    model, geometry, [300, 300, 300], 'point', 'radius', 0.1);

if isempty(selections.coreDomains) || isempty(selections.middleDomains) || ...
        isempty(selections.farDomains) || isempty(bodyDomains) || ...
        isempty(selections.bodyBoundaries) || ...
        isempty(selections.outerBoundaries) || ...
        isempty(selections.referencePoint)
    error('Could not resolve one or more proxy air-domain selections.');
end
if numel(selections.outerBoundaries) ~= 6
    error('Expected six exterior air-box faces; found %d.', ...
        numel(selections.outerBoundaries));
end
end

function add_block(geom, tag, size_m, position_m)
geom.create(tag, 'Block');
geom.feature(tag).set('size', arrayfun(@(value) sprintf('%g[m]', value), ...
    size_m, 'UniformOutput', false));
geom.feature(tag).set('pos', arrayfun(@(value) sprintf('%g[m]', value), ...
    position_m, 'UniformOutput', false));
end
