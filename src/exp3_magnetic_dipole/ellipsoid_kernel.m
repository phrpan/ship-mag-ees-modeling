function F = ellipsoid_kernel(pts_xyz, semiaxes_m, center_xyz)
%ELLIPSOID_KERNEL 均匀磁化长旋转椭球的外部场核矩阵。
% semiaxes_m = [a,b] 为沿 X 的长半轴和横向短半轴，要求 a >= b。
% 输入磁矩 [mx;my;mz] 的单位为 A·m^2，输出按 [Bx;By;Bz] 堆叠。

arguments
    pts_xyz (:,3) double {mustBeReal,mustBeFinite}
    semiaxes_m (1,2) double {mustBeReal,mustBeFinite,mustBePositive} = [16,2.5]
    center_xyz (1,3) double {mustBeReal,mustBeFinite} = [0,0,0]
end
a = semiaxes_m(1);
b = semiaxes_m(2);
if a < b
    error('magnetic_hybrid:InvalidSemiaxes', '沿 X 的半轴必须大于或等于横向半轴。');
end

xyz = pts_xyz - center_xyz;
inside = (xyz(:,1)/a).^2 + sum((xyz(:,2:3)/b).^2,2) <= 1;
if any(inside)
    error('magnetic_hybrid:InteriorQuery', '均匀磁化椭球核仅支持椭球外部测点。');
end
if a == b
    % 均匀磁化球的外部场恰为点偶极子场。
    F = dipole_array_kernel(pts_xyz, center_xyz);
    return
end

% 求共焦椭球参数 lambda，切换二次公式以避免近表面相消。
x2 = xyz(:,1).^2;
rho2 = sum(xyz(:,2:3).^2,2);
linear = a^2 + b^2 - x2 - rho2;
constant = a^2*b^2 - b^2*x2 - a^2*rho2;
discriminant = sqrt(linear.^2 - 4*constant);
lambda = (discriminant - linear)/2;
positive = linear >= 0;
lambda(positive) = -2*constant(positive) ./ ...
    (discriminant(positive) + linear(positive));

axes2 = lambda + [a^2,b^2,b^2];
delta = sqrt(axes2(:,1)) .* axes2(:,2);
gradient_term = xyz ./ axes2;
dLambda = 2*gradient_term ./ sum(gradient_term.^2,2);

% 对椭球势积分采用有限区间变量替换 u=sqrt(a^2+lambda)/sqrt(a^2+s)。
% 此写法在逐渐接近球形时也不需要两个很接近的解析项相减。
[u, weight] = quadrature();
q = (a^2-b^2) ./ axes2(:,1);
denominator = 1 - q .* u.'.^2;
scale = 2 ./ axes2(:,1).^(3/2);
integral_x = scale .* ((1 ./ denominator) * weight);
integral_y = scale .* ((1 ./ denominator.^2) * weight);
integrals = [integral_x, integral_y, integral_y];

% 将均匀磁化强度换算为总磁矩，并对外部标势取负梯度。
n = size(pts_xyz,1);
F = zeros(3*n,3);
for i = 1:3
    rows = (i-1)*n + (1:n);
    values = (dLambda(:,i) ./ delta) .* gradient_term;
    values(:,i) = values(:,i) - integrals(:,i);
    F(rows,:) = 1.5e-7 * values;
end
end

function [u, weight] = quadrature()
% Gauss–Legendre 节点映射至 [0,1]，权重包含被积项 u^2。
persistent nodes weights
if isempty(nodes)
    j = 1:63;
    beta = j ./ sqrt(4*j.^2 - 1);
    [V,D] = eig(diag(beta,1) + diag(beta,-1), 'vector');
    nodes = (D + 1)/2;
    weights = V(1,:).'.^2 .* nodes.^2;
end
u = nodes;
weight = weights;
end
