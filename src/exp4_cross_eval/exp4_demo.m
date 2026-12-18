function varargout = exp4_demo(action, varargin)
% 用合成偶极场和最小二乘桩模型验证评测流水线。
switch action
    case "field"
        caseIndex = varargin{1};
        depth = varargin{2};
        [X,Y] = meshgrid(-40:2:40);
        xyz = [X(:),Y(:),repmat(depth,numel(X),1)];
        centers = [-9 0 0; 0 1 1.8; 10 -1 0; -2 0 4.2];
        moments = [-2 1 -21; 9 -2 -28; 4 0 -15; 3 4 -8] * 1e3;
        factors = [0.12 0.16 1; 1 0.25 0.58; 0.72 1 0.76];
        moments = moments .* factors(caseIndex,:);
        B = reshape(dipole_kernel(xyz,centers)*reshape(moments.',[],1),3,[]).';
        varargout = {xyz,B};
    case "train"
        method = varargin{1};
        xyz = varargin{2};
        observed = varargin{3};
        locations = {[-10 0 0;0 0 0;10 0 0], ...
            [-9 0 0;0 1 1.8;10 -1 0;-2 0 3], ...
            [(-12:2:12).',zeros(13,2)], ...
            [(-12:2:12).',zeros(13,2)], ...
            [-12 0 0;-5 0 0;2 0 1;10 0 0]};
        damping = [0, 0, 0, 5e-3, 2e-3];
        centers = locations{method};
        K = dipole_kernel(xyz,centers);
        [U,S,V] = svd(K,'econ');
        singularValues = diag(S);
        penalty = damping(method)*singularValues(1);
        gains = singularValues./(singularValues.^2+penalty^2);
        model.centers = centers;
        model.moments = V*(gains.*(U.'*reshape(observed.',[],1)));
        model.cond_num = singularValues(1)/singularValues(end);
        varargout = {model};
    case "predict"
        model = varargin{1};
        xyz = varargin{2};
        varargout = {reshape(dipole_kernel(xyz,model.centers)*model.moments,3,[]).'};
    otherwise
        error("exp4:BadDemoAction", "Unknown demo action: %s", action)
end
end

function K = dipole_kernel(xyz,centers)
K = zeros(3*size(xyz,1),3*size(centers,1));
for k = 1:size(centers,1)
    r = xyz-centers(k,:);
    r2 = sum(r.^2,2);
    for axis = 1:3
        B = 3*r.*r(:,axis)./r2;
        B(:,axis) = B(:,axis)-1;
        B = 1e-7*B./r2.^1.5;
        K(:,3*(k-1)+axis) = reshape(B.',[],1);
    end
end
end
