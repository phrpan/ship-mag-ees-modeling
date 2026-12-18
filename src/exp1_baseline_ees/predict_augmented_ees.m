function B_pred = predict_augmented_ees(model,query_xyz)
% 调用与基准模型相同的物理线圈正向算子。
B_pred = predict_baseline_ees(model,query_xyz);
end
