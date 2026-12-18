function metrics = configure_proxy_mesh(model, meshProfile, selections)
%CONFIGURE_PROXY_MESH Apply coarse far-field and local near-field mesh sizes.
validateattributes(meshProfile, {'numeric'}, ...
    {'scalar', 'integer', '>=', 0, '<=', 6});

% Columns are core, body-surface, middle, and far-field maximum sizes (m).
profileSizes_m = [ ...
    1.5, 0.20, 8, 50; ...
    3.0, 0.35, 14, 80; ...
    3.5, 0.40, 16, 90; ...
    4.2, 0.45, 18, 100; ...
    5.0, 0.55, 22, 120; ...
    6.5, 0.70, 28, 150; ...
    9.0, 1.00, 38, 190];
sizes = profileSizes_m(meshProfile + 1, :);

mesh = model.component('comp1').mesh.create('mesh1');
mesh.autoMeshSize(8);
mesh.create('ftet1', 'FreeTet');
add_size(mesh, 'coreSize', 3, selections.coreDomains, ...
    sizes(1), sizes(1) / 2, 1.3);
add_size(mesh, 'middleSize', 3, selections.middleDomains, ...
    sizes(3), sizes(3) / 2, 1.4);
add_size(mesh, 'farSize', 3, selections.farDomains, ...
    sizes(4), sizes(4) / 2, 1.5);
add_size(mesh, 'bodySize', 2, selections.bodyBoundaries, ...
    sizes(2), 0.08, 1.3);
mesh.run();

metrics.meshProfile = meshProfile;
metrics.coreMaxSize_m = sizes(1);
metrics.bodyBoundaryMaxSize_m = sizes(2);
metrics.middleMaxSize_m = sizes(3);
metrics.farMaxSize_m = sizes(4);
metrics.globalAutoMeshSetting = 8;
end

function add_size(mesh, tag, dimension, entities, maximum_m, minimum_m, growth)
if isempty(entities)
    error('Cannot configure mesh feature %s with an empty selection.', tag);
end
mesh.feature('ftet1').create(tag, 'Size');
sizeFeature = mesh.feature('ftet1').feature(tag);
sizeFeature.selection.geom('geom1', dimension);
sizeFeature.selection.set(entities);
sizeFeature.set('custom', 'on');
sizeFeature.set('hmax', sprintf('%g[m]', maximum_m));
sizeFeature.set('hmin', sprintf('%g[m]', minimum_m));
sizeFeature.set('hgrad', sprintf('%g', growth));
end
