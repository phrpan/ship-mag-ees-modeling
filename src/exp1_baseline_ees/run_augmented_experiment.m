function summary = run_augmented_experiment()
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(root,'src','common'),fullfile(root,'src','exp1_baseline_ees'));

disp('AUGMENTED EXPERIMENT START');
test_common_operators();
out = fullfile(root,'results','exp1_augmented_proxy',char(java.util.UUID.randomUUID));
mkdir(out);
depths = [-15 -10 -20 -30 15];
rows = zeros(3,6);
for k = 1:3
    t = readtable(fullfile(root,'data',sprintf('sub_case%d_z-15.csv',k)));
    pts = [t.x_m t.y_m t.z_m];
    B = [t.Bx_T t.By_T t.Bz_T];
    opts = struct('case_id',sprintf('case%d',k),'generations',10,'iterations',120);
    model = train_augmented_ees(pts,B,opts);
    model.data_source = 'comsol_proxy_simulation';
    modelFile = fullfile(out,sprintf('model_augmented_ees_case%d.mat',k));
    save(modelFile,'model');
    restored = load(modelFile,'model');
    assert(norm(predict_augmented_ees(model,pts)-predict_augmented_ees(restored.model,pts),'fro') < 1e-18);
    p = model.params;
    coil = table((1:p.num_loops)',cellstr(p.axis_type(:)),p.center_xyz(:,1),p.center_xyz(:,2),p.center_xyz(:,3),p.radius_m,p.current_A,...
        'VariableNames',{'loop_id','axis_type','center_x_m','center_y_m','center_z_m','radius_m','current_A'});
    coilFile = fullfile(out,sprintf('coils_augmented_ees_case%d.csv',k));
    writetable(coil,coilFile);
    reread = readtable(coilFile);
    [~,x,y,z] = biot_savart_loop(pts,reread);
    assert(norm([x y z]-predict_augmented_ees(model,pts),'fro') < 1e-12*norm(B,'fro'));
    rows(k,1)=k;
    for j = 1:numel(depths)
        depth = depths(j);
        if depth > 0
            f = sprintf('sub_case%d_z+%d.csv',k,depth);
        else
            f = sprintf('sub_case%d_z%d.csv',k,depth);
        end
        t = readtable(fullfile(root,'data',f));
        q = [t.x_m t.y_m t.z_m]; ref = [t.Bx_T t.By_T t.Bz_T];
        pred = predict_augmented_ees(model,q);
        rows(k,j+1) = 100*norm(pred-ref,'fro')/norm(ref,'fro');
    end
    fprintf('CASE %d RE pct: %.4f %.4f %.4f %.4f %.4f max_current_A %.3f\n',k,rows(k,2:end),max(abs(p.current_A)));
end
summary = array2table(rows,'VariableNames',{'case_id','z_minus15_train','z_minus10','z_minus20','z_minus30','z_plus15'});
writetable(summary,fullfile(out,'summary.csv'));
disp(summary);
disp('AUGMENTED EXPERIMENT FINISHED');
fprintf('Results: %s\n',out);
end
