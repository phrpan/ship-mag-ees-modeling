function test_exp4_workflow(cfg)
% 验证完整横评、三轴圆环解析解、坐标重排和回代数值比对。
arguments
    cfg.RepoRoot (1,1) string = string(fileparts(fileparts(fileparts(mfilename('fullpath')))))
    cfg.CrossPlots (1,1) logical = true
end
previousPath = path;
restore = onCleanup(@() path(previousPath)); %#ok<NASGU>
coilsPath = fullfile(cfg.RepoRoot,"comsol","backcheck_coils");
addpath(coilsPath)

T = run_cross_evaluation(RepoRoot=cfg.RepoRoot,Mode="demo",Plots=cfg.CrossPlots);
assert(height(T)==2025 && nnz(T.experiment=="A")==1950 && nnz(T.experiment=="B")==60)
assert(all(T.n_eval==1681) && all(isfinite(T.RE)))
tracks = T(T.experiment=="C",:);
assert(height(tracks)==15 && all(tracks.n_train==123) && all(isfinite(tracks.holdout_RE)))
for d = [-10,-20,-30,15]
    a = T.RE(T.experiment=="A" & T.noise_peak_nT==0 & T.eval_z_m==d);
    b = T.RE(T.experiment=="B" & T.eval_z_m==d);
    assert(isequal(a,b))
end

coilCsv = fullfile(coilsPath,"coils_paper_table1_case1_gen4.csv");
[coils,normals] = read_ees_coils(coilCsv);
for axis = 1:3
    one = coils(1,:);
    normal = zeros(1,3); normal(axis) = 1;
    positions = [-2;0;3]*normal + [one.center_x_m,one.center_y_m,one.center_z_m];
    expected = (2*pi*1e-7*one.current_A*one.radius_m^2 ./ ...
        (one.radius_m^2 + [-2;0;3].^2).^(3/2)) * normal;
    calculated = ees_coil_field(one,normal,positions);
    assert(norm(calculated-expected,'fro')/norm(expected,'fro')<1e-12)
end

% 临时构造已知缩放比和反向行序，核查坐标匹配与误差公式。
tmp = string(tempname);
mkdir(tmp)
cleanup = onCleanup(@() rmdir(tmp,'s')); %#ok<NASGU>
names = {'x_m','y_m','z_m','Bx_T','By_T','Bz_T'};
for d = [-15,-10,-20,-30,15]
    [xyz,~] = exp4_demo("field",1,d);
    field = ees_coil_field(coils,normals,xyz,360);
    suffix = "_case1_z"+exp4_depth_label(d)+".csv";
    reference = array2table([xyz,1.02*field],'VariableNames',names);
    fixture = array2table([flipud(xyz),flipud(field)],'VariableNames',names);
    writetable(reference,fullfile(tmp,"sub"+suffix))
    writetable(fixture,fullfile(tmp,"coil_paper_table1"+suffix))
end
metrics = compare_coil_backcheck("case1","paper_table1",RepoRoot=cfg.RepoRoot, ...
    TruthDir=tmp,CoilFieldDir=tmp,CoilCsv=coilCsv,Mode="demo",Plots=true);
assert(height(metrics)==15 && max(metrics.RE(metrics.comparison=="coil_field_vs_biot_savart"))<1e-12)
scaleRows = metrics.comparison=="coil_field_vs_truth";
assert(all(abs(metrics.RE(scaleRows)-0.02/1.02)<1e-12))

bad = fixture;
bad{1,1:3} = bad{2,1:3};
writetable(bad,fullfile(tmp,"duplicate.csv"))
try
    exp4_read_field(fullfile(tmp,"duplicate.csv"),15);
    error("exp4:ExpectedGridFailure","Duplicate coordinates were accepted.")
catch err
    assert(err.identifier=="exp4:BadGrid")
end
disp("EXP4 demo checks passed (2025 benchmark rows, 15 coil checks, XYZ polarity).")
end
