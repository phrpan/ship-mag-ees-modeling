function report = verify_clean_coil_model(modelPath)
%VERIFY_CLEAN_COIL_MODEL Confirm the delivered MPH has no mesh or solution.
arguments
    modelPath (1,1) string
end
assert(exist('mphopen','file')~=0, "exp4:NoLiveLink", ...
    "Start MATLAB with COMSOL LiveLink before checking the MPH file.")
fileInfo = dir(modelPath);
assert(~isempty(fileInfo), "exp4:MissingMph", "Missing COMSOL model: %s",modelPath)
assert(fileInfo.bytes<5e6, "exp4:LargeModel", ...
    "The clean COMSOL model must be smaller than 5 MB.")

model = mphopen(char(modelPath));
meshTags = model.component('comp1').mesh.tags();
solutionTags = model.sol.tags();
report = table(string(modelPath),fileInfo.bytes,numel(meshTags), ...
    numel(solutionTags),'VariableNames', ...
    {'model_path','file_bytes','mesh_count','solution_count'});
assert(isempty(meshTags) && isempty(solutionTags), ...
    "exp4:DirtyMph", "The model contains mesh or solution data.")
fprintf('Verified clean MPH: %d bytes; no mesh or solution.\n',fileInfo.bytes)
disp(report)
end
