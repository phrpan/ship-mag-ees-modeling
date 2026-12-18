function F = dipole_array_kernel(pts_xyz, centers_xyz)
%DIPOLE_ARRAY_KERNEL 生成点磁偶极子三分量磁感应强度矩阵。
% 坐标单位 m，磁矩单位 A·m^2。行按 [Bx(:); By(:); Bz(:)] 排列，
% 列按每个偶极子的 [mx, my, mz] 依次排列。

validateattributes(pts_xyz, {'double'}, {'real','finite','2d','ncols',3});
validateattributes(centers_xyz, {'double'}, {'real','finite','2d','ncols',3});
n = size(pts_xyz, 1);
k = size(centers_xyz, 1);
x = pts_xyz(:,1) - centers_xyz(:,1).';
y = pts_xyz(:,2) - centers_xyz(:,2).';
z = pts_xyz(:,3) - centers_xyz(:,3).';
r2 = x.^2 + y.^2 + z.^2;
if any(r2(:) == 0)
    error('magnetic_hybrid:DipoleSingularity', '测点不能与点偶极子中心重合。');
end

% mu0/(4*pi) = 1e-7 H/m。先单位化位移，避免直接构造 r^5。
inv_r = 1 ./ sqrt(r2);
u = {x .* inv_r, y .* inv_r, z .* inv_r};
scale = 1e-7 * inv_r.^3;
F = zeros(3*n, 3*k);
for i = 1:3
    rows = (i-1)*n + (1:n);
    for j = 1:3
        F(rows,j:3:end) = scale .* (3*u{i}.*u{j} - (i == j));
    end
end
end
