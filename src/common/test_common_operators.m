function report = test_common_operators()
% 独立的离散线积分参考，测试点避开理想导线。
basis = eye(3);
theta = (0:4095)'*(2*pi/4096);
points = [0 0 0; 0.2 -0.6 1.3; -2 1 3; 0 0 2];
quadErr = zeros(3,1);
farErr = zeros(3,1);
axisErr = zeros(3,1);
divErr = zeros(3,1);
for k = 1:3
    ring = struct('center_xyz',[0 0 0],'radius_m',1,'axis_type',k);
    u = basis(mod(k,3)+1,:);
    v = basis(mod(k+1,3)+1,:);
    wire = cos(theta)*u + sin(theta)*v;
    dl = (-sin(theta)*u + cos(theta)*v)*(2*pi/numel(theta));
    reference = zeros(size(points));
    for j = 1:size(points,1)
        r = points(j,:) - wire;
        reference(j,:) = 1e-7*sum(cross(dl,r,2)./vecnorm(r,2,2).^3,1);
    end
    field = reshape(biot_savart_loop(points,ring),[],3);
    quadErr(k) = max(vecnorm(field-reference,2,2)./vecnorm(reference,2,2));
    assert(dot(field(1,:),basis(k,:))>0,'圆心极性错误');
    % 选取与轴线成 45 度的固定观测方向，记录有限距离的偶极近似误差。
    direction = (basis(k,:)+u)/sqrt(2);
    exact = biot_savart_loop(100*direction,ring);
    dipole = pi*1e-7*(3*direction(k)*direction-basis(k,:))'/100^3;
    farErr(k) = norm(exact-dipole)/norm(exact);
    onAxis = biot_savart_loop(100*basis(k,:),ring);
    axisErr(k) = norm(onAxis-2*pi*1e-7*basis(k,:)'/100^3)/norm(onAxis);
    assert(abs(axisErr(k)-((1+1e-4)^1.5-1))<1e-10);
    h = 1e-5;
    sample = [1.4 2.1 -1.7]+h*[basis;-basis];
    values = reshape(biot_savart_loop(sample,ring),6,3);
    gradient = (values(1:3,:)-values(4:6,:))/(2*h);
    divErr(k) = abs(trace(gradient))/norm(gradient,'fro');
end
report = table(quadErr,farErr,axisErr,divErr,'RowNames',{'X','Y','Z'});
disp(report)
assert(all(quadErr<1e-12) && all(farErr<1e-4) && all(divErr<1e-7));
rings = struct('center_xyz',zeros(3),'radius_m',1,'axis_type','XYZ');
currents = [1;-2;3];
[A,x,y,z] = biot_savart_loop(points,rings,currents);
metrics = calc_error_metrics([x y z],reshape(A*currents,[],3),A);
assert(metrics.RRE < 1e-14 && isfinite(metrics.cond_num));
noisy = calc_error_metrics([1 0 0],[2 0 0],[],[1 0 0]);
assert(noisy.RRE==0.5 && noisy.RE==0);
end

