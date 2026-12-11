function B = ees_coil_field(coils,normals,points,segments)
% 对有符号电流圆环进行毕奥–萨伐尔周期数值积分。
arguments
    coils table
    normals (:,3) double
    points (:,3) double {mustBeFinite,mustBeReal}
    segments (1,1) double {mustBeInteger,mustBePositive} = 720
end
theta = (0:segments-1)' * (2*pi/segments);
centers = [coils.center_x_m,coils.center_y_m,coils.center_z_m];
B = zeros(size(points));
for k = 1:height(coils)
    if coils.current_A(k)==0, continue; end
    normal = normals(k,:);
    u = circshift(normal,1);
    v = cross(normal,u);
    radius = coils.radius_m(k);
    local = points-centers(k,:);
    heightAbove = local*normal.';
    radial = vecnorm(local-heightAbove.*normal,2,2);
    assert(all(hypot(radial-radius,heightAbove)>max(radius,1)*1e-10), ...
        "exp4:OnWire", "A sample lies on the zero-thickness wire of coil %s.", string(coils.loop_id(k)))
    ring = radius*(cos(theta)*u+sin(theta)*v);
    tangent = radius*(-sin(theta)*u+cos(theta)*v);
    linearFactor = 1e-7*coils.current_A(k)*(2*pi/segments);
    for first = 1:256:size(points,1)
        indices = first:min(first+255,size(points,1));
        r = reshape(local(indices,:),[],1,3)-reshape(ring,1,[],3);
        direction = repmat(reshape(tangent,1,[],3),numel(indices),1,1);
        value = cross(direction,r,3)./sum(r.^2,3).^1.5;
        B(indices,:) = B(indices,:) + linearFactor*reshape(sum(value,2),[],3);
    end
end
end
