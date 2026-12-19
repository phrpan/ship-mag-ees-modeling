function outputs = run_coil_backcheck_batch(cfg)
%RUN_COIL_BACKCHECK_BATCH Batch-solve and verify inverted EES coil models in COMSOL mf.
arguments
    cfg.RepoRoot (1,1) string = string(fileparts(fileparts(fileparts(mfilename('fullpath')))))
    cfg.CaseId (1,1) string {mustBeMember(cfg.CaseId,["case1","case2","case3"])} = "case1"
    cfg.CoreSizes_m (1,:) double {mustBeFinite,mustBePositive} = [12,8]
    cfg.CoreRadius_m (1,1) double {mustBeFinite,mustBePositive} = 80
    cfg.FarMaxSize_m (1,1) double {mustBeFinite,mustBePositive} = 100
    cfg.MeshSize (1,1) double {mustBeInteger,mustBeInRange(cfg.MeshSize,1,9)} = 4
    cfg.MaxAdjacentRE (1,1) double {mustBeFinite,mustBePositive} = 0.03
    cfg.Plots (1,1) logical = true
end
assert(numel(cfg.CoreSizes_m)>=2 && all(diff(cfg.CoreSizes_m)<0), ...
    "exp4:BadMeshSweep", "CoreSizes_m must contain at least two strictly decreasing sizes.")
assert(exist('mphsave','file')~=0, "exp4:NoLiveLink", ...
    "Start MATLAB with a licensed COMSOL LiveLink connection before running the backcheck.")

coilDir = fullfile(cfg.RepoRoot,"comsol","backcheck_coils");
fieldDir = fullfile(cfg.RepoRoot,"results","backcheck","fields");
outDir = fullfile(cfg.RepoRoot,"results","backcheck");
if ~isfolder(fieldDir), mkdir(fieldDir); end
if ~isfolder(outDir), mkdir(outDir); end
methods = ["baseline_ees","improved_vpees"];
depths = [-15,-10,-20,-30,15];
modelPath = fullfile(coilDir,"ees_coil_backcheck_clean.mph");
convergenceRows = {};
edgeSignRows = {};
metricTables = {};
originalPath = path;
restorePath = onCleanup(@() path(originalPath)); %#ok<NASGU>
addpath(coilDir)
addpath(fullfile(cfg.RepoRoot,"src","exp4_cross_eval"))
import com.comsol.model.util.*

for method = methods
    coilCsv = fullfile(cfg.RepoRoot,"results","models", ...
        "coils_"+method+"_"+cfg.CaseId+".csv");
    assert(isfile(coilCsv), "exp4:MissingCoils", "Missing coil table: %s",coilCsv)
    [coils,~] = read_ees_coils(coilCsv);
    edgeSigns = [];
    previousFields = {};
    previousCoreSize_m = NaN;
    for meshIndex = 1:numel(cfg.CoreSizes_m)
        coreMaxSize_m = cfg.CoreSizes_m(meshIndex);
        timer = tic;
        if isempty(edgeSigns)
            [model,edgeSigns,modelTag] = build_coil_backcheck( ...
                coilCsv,cfg.CaseId,method, ...
                RepoRoot=cfg.RepoRoot,Radius_m=300, ...
                CoreRadius_m=cfg.CoreRadius_m,CoreMaxSize_m=coreMaxSize_m, ...
                FarMaxSize_m=cfg.FarMaxSize_m,MeshSize=cfg.MeshSize, ...
                ModelPath=modelPath);
            for coilIndex = 1:height(coils)
                edgeSignRows{end+1,1} = table(method,cfg.CaseId, ...
                    string(coils.loop_id(coilIndex)), ...
                    string(coils.axis_type(coilIndex)),edgeSigns(coilIndex), ...
                    'VariableNames',{'method_id','case_id','loop_id', ...
                    'axis_type','verified_edge_sign'}); %#ok<AGROW>
            end
        else
            [model,~,modelTag] = build_coil_backcheck( ...
                coilCsv,cfg.CaseId,method, ...
                RepoRoot=cfg.RepoRoot,Radius_m=300, ...
                CoreRadius_m=cfg.CoreRadius_m,CoreMaxSize_m=coreMaxSize_m, ...
                FarMaxSize_m=cfg.FarMaxSize_m,MeshSize=cfg.MeshSize, ...
                EdgeSigns=edgeSigns,ModelPath=modelPath);
        end
        buildTime_s = toc(timer);
        solutionInfo = mphsolinfo(model);
        assert(isfield(solutionInfo,'size') && ~isempty(solutionInfo.size), ...
            "exp4:MissingSolution", "COMSOL returned no solution size for %s.",method)
        dofCount = prod(double(solutionInfo.size));
        currentFields = sample_planes(model,depths);
        for planeIndex = 1:numel(depths)
            if ~isempty(previousFields)
                difference = currentFields{planeIndex}-previousFields{planeIndex};
                referenceNorm = norm(currentFields{planeIndex},'fro');
                assert(referenceNorm>0,"exp4:ZeroField", ...
                    "A zero field cannot be used for mesh convergence at z=%g m.",depths(planeIndex))
                adjacentRE = norm(difference,'fro')/referenceNorm;
                pointError = vecnorm(difference,2,2);
                fieldRMSE_T = sqrt(mean(pointError.^2));
                maxDifference_T = max(pointError);
                convergenceRows{end+1,1} = table(method,cfg.CaseId, ...
                    300,cfg.CoreRadius_m,cfg.FarMaxSize_m, ...
                    previousCoreSize_m,coreMaxSize_m,depths(planeIndex), ...
                    adjacentRE,fieldRMSE_T,maxDifference_T,dofCount,buildTime_s, ...
                    adjacentRE<cfg.MaxAdjacentRE, ...
                    'VariableNames',{'method_id','case_id','outer_radius_m', ...
                    'core_radius_m','far_hmax_m','coarse_core_hmax_m', ...
                    'fine_core_hmax_m','z_m','adjacent_field_RE', ...
                    'field_RMSE_T','max_point_difference_T','DOFs', ...
                    'build_time_s','under_RE_threshold'}); %#ok<AGROW>
            end
        end
        previousFields = currentFields;
        previousCoreSize_m = coreMaxSize_m;
        ModelUtil.remove(char(modelTag));
        clear model
    end
    methodMetrics = compare_coil_backcheck(cfg.CaseId,method, ...
        RepoRoot=cfg.RepoRoot,CoilCsv=coilCsv,Depths=depths, ...
        Mode="fem",Plots=cfg.Plots);
    metricTables{end+1,1} = methodMetrics; %#ok<AGROW>
end

meshMetrics = vertcat(convergenceRows{:});
edgeSignsTable = vertcat(edgeSignRows{:});
allMetrics = vertcat(metricTables{:});
writetable(meshMetrics,fullfile(outDir,"coil_backcheck_mesh_convergence.csv"))
writetable(edgeSignsTable,fullfile(outDir,"coil_backcheck_edge_signs_"+cfg.CaseId+".csv"))
writetable(allMetrics,fullfile(outDir,"coil_backcheck_metrics_all_"+cfg.CaseId+".csv"))

finalPair = meshMetrics.fine_core_hmax_m==cfg.CoreSizes_m(end);
maxFinalRE = max(meshMetrics.adjacent_field_RE(finalPair));
outputs = struct('MeshConvergence',meshMetrics,'EdgeSigns',edgeSignsTable, ...
    'ErrorMetrics',allMetrics,'MaxFinalAdjacentRE',maxFinalRE, ...
    'ConvergenceThreshold',cfg.MaxAdjacentRE,'ModelPath',modelPath);
fprintf('Final adjacent local-mesh field RE: %.4f%% (limit %.4f%%).\n', ...
    100*maxFinalRE,100*cfg.MaxAdjacentRE);
if maxFinalRE>=cfg.MaxAdjacentRE
    warning("exp4:MeshNotConverged", ...
        "At least one final-plane mesh difference exceeds the configured threshold; refine CoreSizes_m.")
end
verify_clean_coil_model(modelPath);
end

function fields = sample_planes(model,depths)
[xGrid,yGrid] = meshgrid(-40:2:40);
fields = cell(1,numel(depths));
for planeIndex = 1:numel(depths)
    xyz = [xGrid(:)';yGrid(:)';depths(planeIndex)*ones(1,numel(xGrid))];
    [bx,by,bz] = mphinterp(model,{'mf.Bx','mf.By','mf.Bz'}, ...
        'coord',xyz,'edim','domain','ext',0,'unit',{'T','T','T'});
    value = [bx(:),by(:),bz(:)];
    assert(isequal(size(value),[1681,3]) && all(isfinite(value),'all'), ...
        "exp4:InvalidMeshSample", ...
        "COMSOL returned invalid field values at z=%g m.",depths(planeIndex))
    fields{planeIndex} = value;
end
end
