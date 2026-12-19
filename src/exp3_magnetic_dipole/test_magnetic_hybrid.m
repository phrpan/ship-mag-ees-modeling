function test_magnetic_hybrid()
%TEST_MAGNETIC_HYBRID 磁偶极子与旋转椭球混合等效源模块的数值回归测试。

test_kernels();
test_linear_fit();
test_mopso();
fprintf('磁性混合源数值测试通过（正演核、线性反演、MOPSO）。\n');
end

function test_kernels()
F = dipole_array_kernel([0,0,2],[0,0,0]);
assert(norm(F-1e-7/8*diag([-1,-1,2]),'fro') < 1e-22);
pts = [2,3,8; 3,-4,1000; -30,15,-16];
c = [1,-2,0];
assert(isequal(ellipsoid_kernel(pts,[2,2],c),dipole_array_kernel(pts,c)));

far = [9000,12000,15000; -12500,8000,30000];
E = ellipsoid_kernel(far);
D = dipole_array_kernel(far,[0,0,0]);
assert(norm(E-D,'fro')/norm(D,'fro') < 2e-6);

% Y/Z 轴对称性，以及轴线上横向分量与独立积分的一致性。
a = 16;
b = 2.5;
x = 18;
lambda = x^2-a^2;
Ey = ellipsoid_kernel([x,0,0],[a,b]);
reference_y = -1.5e-7 * integral(@(s) 1 ./ (sqrt(a^2+s).*(b^2+s).^2), ...
    lambda,Inf,'AbsTol',1e-14,'RelTol',1e-10);
assert(abs(Ey(2,2)-reference_y) < abs(reference_y)*1e-8);
assert(abs(Ey(2,2)-Ey(3,3)) < 1e-20);
assert(abs(trace(Ey)) < 1e-20);

try
    ellipsoid_kernel([0,0,0]);
    error('test:InteriorNotRejected','位于椭球内部的点应报错。');
catch failure
    assert(strcmp(failure.identifier,'magnetic_hybrid:InteriorQuery'));
end
end

function test_linear_fit()
[x,y] = ndgrid(-8:4:8,-8:4:8);
pts = [x(:),y(:),-12*ones(numel(x),1)];
centers = [-7,0,0; 3,0,0; 8,0,0];
F = [dipole_array_kernel(pts,centers),ellipsoid_kernel(pts)];
known = [1:6,-3:2].';
B = reshape(F*known,[],3);
opts = struct('solver','ols','dipole_centers_m',centers,'case_id','test');
model = train_magnetic_hybrid(pts,B,opts);
assert(model.train_RE < 1e-12);
assert(norm(model.params.moments_Am2-known)/norm(known) < 1e-9);
assert(magnetic_relative_error(predict_magnetic_hybrid(model,pts),B) < 1e-12);

opts.solver = 'tikhonov';
opts.lambda = norm(F,2)*0.1;
regular = train_magnetic_hybrid(pts,B,opts);
reference = [F;opts.lambda*eye(size(F,2))] \ [B(:);zeros(size(F,2),1)];
assert(norm(regular.params.moments_Am2-reference)/norm(reference) < 1e-10);
assert(norm(regular.params.moments_Am2) < norm(model.params.moments_Am2));
automatic = train_magnetic_hybrid(pts,B,rmfield(opts,'lambda'));
assert(automatic.params.lambda > 0 && isfinite(automatic.params.lambda));
assert(isfinite(automatic.train_RE));

rank_deficient = train_magnetic_hybrid(pts,B,struct('solver','ols', ...
    'dipole_centers_m',[centers;centers(1,:)]));
assert(isinf(rank_deficient.cond_num) && rank_deficient.train_RE < 1e-12);
under = train_magnetic_hybrid(pts(1,:),B(1,:),struct('solver','ols'));
assert(isinf(under.cond_num) && under.train_RE < 1e-12);
assert(isequal(size(predict_magnetic_hybrid(model,zeros(0,3))),[0,3]));
end

function test_mopso()
[x,y] = ndgrid(-12:6:12,-12:6:12);
pts = [x(:),y(:),-12*ones(numel(x),1)];
F = [dipole_array_kernel(pts,[-5,0,0; 1,0.2,0; 8,0,0]),ellipsoid_kernel(pts)];
B = reshape(F*[1:6,-1:-1:-6].',[],3);
opts = struct('solver','mopso','mopso_count_range',[2,4], ...
    'mopso_swarm_size',10,'mopso_iterations',5,'seed',2026);
before = rng;
a = train_magnetic_hybrid(pts,B,opts);
b = train_magnetic_hybrid(pts,B,opts);
assert(isequal(rng,before));
assert(isequal(a.params.dipole_centers_m,b.params.dipole_centers_m));
assert(isequal(a.iter_history.pareto_objectives,b.iter_history.pareto_objectives));
p = a.iter_history;
assert(all(diff(a.params.dipole_centers_m(:,1)) > 0));
assert(p.pareto_objectives(p.selected_pareto_index,1) <= p.accuracy_threshold);
for i = 1:size(p.pareto_objectives,1)
    scores = p.pareto_objectives;
    assert(~any(all(scores <= scores(i,:),2) & any(scores < scores(i,:),2)));
end
end
