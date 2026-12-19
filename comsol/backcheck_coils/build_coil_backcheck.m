function [model,edgeSigns,modelTag] = build_coil_backcheck(coilCsv,caseId,method,cfg)
% 通过 COMSOL LiveLink 建立、求解、导出并保存三维 mf 轻量模型。
arguments
    coilCsv (1,1) string
    caseId (1,1) string {mustBeMember(caseId,["case1","case2","case3"])}
    method (1,1) string
    cfg.RepoRoot (1,1) string = string(fileparts(fileparts(fileparts(mfilename('fullpath')))))
    cfg.Radius_m (1,1) double {mustBeFinite,mustBePositive} = 300
    cfg.CoreRadius_m (1,1) double {mustBeFinite,mustBePositive} = 80
    cfg.CoreMaxSize_m (1,1) double {mustBeFinite,mustBePositive} = 8
    cfg.FarMaxSize_m (1,1) double {mustBeFinite,mustBePositive} = 100
    cfg.MeshSize (1,1) double {mustBeInteger,mustBeInRange(cfg.MeshSize,1,9)} = 4
    cfg.EdgeSigns (1,:) double {mustBeMember(cfg.EdgeSigns,[-1,1])} = double.empty(1,0)
    cfg.Solve (1,1) logical = true
    cfg.ModelPath (1,1) string = fullfile(fileparts(mfilename('fullpath')),"ees_coil_backcheck_clean.mph")
end
assert(~isempty(regexp(method,'^[A-Za-z0-9_]+$','once')), "exp4:BadMethod", "Invalid method ID.")
assert(exist('mphsave','file')~=0, "exp4:NoLiveLink", ...
    "Start MATLAB with a licensed COMSOL LiveLink connection before building the model.")
[coils,normals] = read_ees_coils(coilCsv);
originalPath = path;
restore = onCleanup(@() path(originalPath)); %#ok<NASGU>
addpath(fullfile(cfg.RepoRoot,"src","exp4_cross_eval"))
centers = [coils.center_x_m,coils.center_y_m,coils.center_z_m];
assert(cfg.Radius_m>cfg.CoreRadius_m && ...
    cfg.CoreRadius_m>sqrt(40^2+40^2+30^2) && ...
    all(vecnorm(centers,2,2)+(4*coils.radius_m)<cfg.CoreRadius_m), ...
    "exp4:SmallDomain", ...
    "The local and outer spheres must contain all samples, coils, and direction-check points.")
edgeSigns = cfg.EdgeSigns;
if isempty(edgeSigns)
    assert(cfg.Solve, "exp4:UnverifiedSigns", "Provide verified EdgeSigns when Solve is false.")
elseif numel(edgeSigns) ~= height(coils)
    error("exp4:BadSigns", "Provide one verified COMSOL edge sign per CSV row.")
end

modelUtil = 'com.comsol.model.util.ModelUtil';
modelTag = string(javaMethod('uniquetag',modelUtil,'eesBackcheck'));
model = javaMethod('create',modelUtil,char(modelTag));
model.label(char("EES coil backcheck "+method+" "+caseId));
model.component.create('comp1',true);
component = model.component('comp1');
component.geom.create('geom1',3);
geom = component.geom('geom1');
geom.lengthUnit('m');
model.param.set('Rdomain',si(cfg.Radius_m,'m'));
geom.create('air','Sphere');
geom.feature('air').set('r','Rdomain');
model.param.set('Rcore',si(cfg.CoreRadius_m,'m'));
geom.create('coreCut','Sphere');
geom.feature('coreCut').set('r','Rcore');
geom.create('coreAir','Sphere');
geom.feature('coreAir').set('r','Rcore');
geom.create('farAir','Difference');
geom.feature('farAir').selection('input').set({'air'});
geom.feature('farAir').selection('input2').set({'coreCut'});
ringTags = cell(1,height(coils));
for k = 1:height(coils)
    % 按 X、Y、Z 法向依次使用平面基 (y,z)、(z,x)、(x,y)。
    u = circshift(normals(k,:),1);
    v = cross(normals(k,:),u);
    tag = sprintf('ring%d',k);
    ringTags{k} = tag;
    r = sprintf('rad%d',k);
    model.param.set(r,si(coils.radius_m(k),'m'));
    model.param.set(amp_tag(k),'0[A]');
    expr = cell(1,3);
    for axis = 1:3
        offset = sprintf('ctr%d_%d',k,axis);
        model.param.set(offset,si(centers(k,axis),'m'));
        expr{axis} = sprintf('%s+%s*(%d*cos(s)+%d*sin(s))',offset,r,u(axis),v(axis));
    end
    geom.create(tag,'ParametricCurve');
    feature = geom.feature(tag);
    feature.label(char("Coil "+string(coils.loop_id(k))));
    feature.set('parmax',2*pi);
    feature.set('coord',expr);
    feature.set('selresult','on');
    feature.set('selresultshow','edg');
end
geom.create('airDomains','Union');
geom.feature('airDomains').selection('input').set( ...
    [{'farAir','coreAir'},ringTags]);
geom.feature('airDomains').set('intbnd','on');
geom.run;
coreBounds = [-cfg.CoreRadius_m,cfg.CoreRadius_m; ...
    -cfg.CoreRadius_m,cfg.CoreRadius_m; -cfg.CoreRadius_m,cfg.CoreRadius_m];
allBounds = [-cfg.Radius_m,cfg.Radius_m; ...
    -cfg.Radius_m,cfg.Radius_m; -cfg.Radius_m,cfg.Radius_m];
coreDomains = mphselectbox(model,'geom1',coreBounds,'domain');
allDomains = mphselectbox(model,'geom1',allBounds,'domain');
farDomains = setdiff(allDomains,coreDomains);
assert(~isempty(coreDomains) && ~isempty(farDomains) && ...
    isempty(intersect(coreDomains,farDomains)), ...
    "exp4:MeshRegions", "Could not resolve disjoint near-field and far-field domains.")
component.physics.create('mf','InductionCurrents','geom1');
mf = component.physics('mf');
allEdges = [];
for k = 1:height(coils)
    named = sprintf('geom1_ring%d_edg',k);
    edges = double(component.selection(named).entities(1));
    assert(~isempty(edges) && isempty(intersect(allEdges,edges)), "exp4:AmbiguousCoilEdges", ...
        "Ring %s is missing or shares a fused edge. Inspect selections in COMSOL.", string(coils.loop_id(k)))
    allEdges = union(allEdges,edges);
    tag = sprintf('ec%d',k);
    mf.create(tag,'EdgeCurrent',1);
    mf.feature(tag).selection.named(named);
    mf.feature(tag).set('Ie',amp_tag(k));
end
component.mesh.create('mesh1');
mesh = component.mesh('mesh1');
mesh.autoMeshSize(cfg.MeshSize);
mesh.create('farSize','Size');
farSize = mesh.feature('farSize');
farSize.selection.geom('geom1',3);
farSize.selection.set(farDomains);
farSize.set('custom','on');
farSize.set('hmax',si(cfg.FarMaxSize_m,'m'));
farSize.set('hmin',si(cfg.FarMaxSize_m/4,'m'));
farSize.set('hgrad','1.5');
mesh.create('coreSize','Size');
coreSize = mesh.feature('coreSize');
coreSize.selection.geom('geom1',3);
coreSize.selection.set(coreDomains);
coreSize.set('custom','on');
coreSize.set('hmax',si(cfg.CoreMaxSize_m,'m'));
coreSize.set('hmin',si(cfg.CoreMaxSize_m/4,'m'));
coreSize.set('hgrad','1.3');
mesh.create('edgeSize','Size');
mesh.feature('edgeSize').selection.geom('geom1',1);
mesh.feature('edgeSize').selection.set(allEdges);
mesh.feature('edgeSize').set('custom','on');
mesh.feature('edgeSize').set('hmaxactive',true);
mesh.feature('edgeSize').set('hmax',si(min(coils.radius_m)/5,'m'));
mesh.create('ftet1','FreeTet');
model.study.create('std1');
study = model.study('std1');
study.create('stat','Stationary');

if isempty(edgeSigns)
    edgeSigns = ones(1,height(coils));
    mesh.run;
    for k = 1:height(coils)
        % 每次只给一环通入 +1 A，核验建模后的边方向。
        model.param.set(amp_tag(k),'1[A]');
        study.run;
        normal = normals(k,:);
        u = circshift(normal,1);
        points = centers(k,:)+coils.radius_m(k)*[2*normal; 3*normal+u; -2*normal+u];
        actual = interpolate(model,points);
        unitLoop = coils(k,:);
        unitLoop.current_A = 1;
        expected = ees_coil_field(unitLoop,normal,points);
        edgeSigns(k) = sign(sum(actual.*expected,'all'));
        errorRE = norm(actual-edgeSigns(k)*expected,'fro')/norm(expected,'fro');
        assert(edgeSigns(k)~=0 && errorRE<0.20, "exp4:CoilDirectionCheck", ...
            "Ring %s orientation check failed (RE %.3g). Refine the mesh or inspect all edge arrows.", ...
            string(coils.loop_id(k)),errorRE)
        model.param.set(amp_tag(k),'0[A]');
    end
end
for k = 1:height(coils)
    model.param.set(amp_tag(k),si(edgeSigns(k)*coils.current_A(k),'A'));
end
if cfg.Solve
    study.run;
    export_fields(model,cfg.RepoRoot,caseId,method);
end
folder = fileparts(cfg.ModelPath);
if strlength(folder)>0 && ~isfolder(folder)
    mkdir(folder);
end
save_clean_copy(model,cfg.ModelPath,modelUtil);
end

function value = si(number,unit)
value = sprintf('%.17g[%s]',number,unit);
end

function tag = amp_tag(k)
tag = sprintf('Icoil%d',k);
end

function save_clean_copy(model,modelPath,modelUtil)
folder = fileparts(modelPath);
stagingPath = string(tempname(folder))+".mph";
stagingCleanup = onCleanup(@() delete_if_present(stagingPath)); %#ok<NASGU>
mphsave(model,char(stagingPath),'copy','on','excludedata','on','optimize','size');
cleanTag = char(javaMethod('uniquetag',modelUtil,'cleanBackcheck'));
cleanModel = mphopen(char(stagingPath),cleanTag);
meshTags = cleanModel.component('comp1').mesh.tags();
for meshIndex = 1:numel(meshTags)
    cleanModel.component('comp1').mesh.remove(char(meshTags(meshIndex)));
end
solutionTags = cleanModel.sol.tags();
for solutionIndex = 1:numel(solutionTags)
    cleanModel.sol.remove(char(solutionTags(solutionIndex)));
end
mphsave(cleanModel,char(modelPath),'copy','on','excludedata','on','optimize','size');
javaMethod('remove',modelUtil,cleanTag);
info = dir(modelPath);
assert(~isempty(info), "exp4:MissingMph", "COMSOL did not save %s.",modelPath)
assert(info.bytes<5e6, "exp4:LargeModel", ...
    "Clean model is %.2f MB; the project limit is 5 MB.",info.bytes/1e6)
clear stagingCleanup
end

function delete_if_present(filePath)
if isfile(filePath)
    delete(filePath);
end
end

function B = interpolate(model,xyz)
[bx,by,bz] = mphinterp(model,{'mf.Bx','mf.By','mf.Bz'},'coord',xyz.', ...
    'edim','domain','ext',0,'unit',{'T','T','T'});
B = [bx(:),by(:),bz(:)];
validateattributes(B,{'double'},{'real','finite','size',size(xyz)})
end

function export_fields(model,root,caseId,method)
out = fullfile(root,"results","backcheck","fields");
if ~isfolder(out), mkdir(out); end
[X,Y] = meshgrid(-40:2:40);
for z = [-15,-10,-20,-30,15]
    xyz = [X(:),Y(:),repmat(z,numel(X),1)];
    B = interpolate(model,xyz);
    data = array2table([xyz,B],'VariableNames',{'x_m','y_m','z_m','Bx_T','By_T','Bz_T'});
    writetable(data,fullfile(out,"coil_"+method+"_"+caseId+"_z"+exp4_depth_label(z)+".csv"))
end
end
