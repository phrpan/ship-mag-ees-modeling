function B_pred = predict_magnetic_hybrid(model, query_xyz)
%PREDICT_MAGNETIC_HYBRID 预测外部测点的三分量磁感应强度，单位 T。
validateattributes(query_xyz, {'double'}, {'real','finite','2d','ncols',3});
p = model.params;
F = [dipole_array_kernel(query_xyz, p.dipole_centers_m), ...
     ellipsoid_kernel(query_xyz, p.ellipsoid_semiaxes_m, p.ellipsoid_center_m)];
B_pred = reshape(F*p.moments_Am2, size(query_xyz,1), 3);
end
