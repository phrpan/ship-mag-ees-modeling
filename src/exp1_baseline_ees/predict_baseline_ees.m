function B_pred = predict_baseline_ees(model,query_xyz)
% 输出为 K 行三分量磁感应强度，单位 T。
[~,x,y,z] = biot_savart_loop(query_xyz,model.params);
B_pred = [x y z];
end
