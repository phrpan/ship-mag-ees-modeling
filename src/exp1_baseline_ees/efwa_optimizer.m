function [best,score,trace] = efwa_optimizer(cost,seed,limit,iterations)
% 每行一个候选解。cost 返回一列代价，seed 是上一代保留的解。
n = 10;
budget = 36;
dim = numel(seed);
pool = limit*(2*rand(n,dim)-1);
pool(1,:) = seed(:)';
values = cost(pool);
[score,index] = min(values);
best = pool(index,:);
trace = zeros(iterations,1);
for g = 1:iterations
    bad = values-min(values);
    good = max(values)-values;
    % 随迭代将搜索半径从初值衰减到 2%，保留初期全局搜索与后期局部细化。
    radius_scale = 0.02 + 0.98 * (1 - (g - 1) / max(iterations - 1, 1))^2;
    radius = limit * radius_scale * (bad + eps) / (sum(bad) + eps);
    counts = round(max(0.05*budget,min(0.4*budget,budget*(good+eps)/(sum(good)+eps))));
    parent = repelem((1:n)',counts);
    mask = rand(numel(parent),dim)<0.5;
    sparks = pool(parent,:) + radius(parent).*(2*rand(size(mask))-1).*mask;
    chosen = pool(randi(n,6,1),:);
    sigma = 1-0.95*(g-1)/max(1,iterations-1);
    mutants = chosen+(best-chosen).*randn(size(chosen))*sigma.*(rand(size(chosen))<0.5);
    children = [sparks;mutants];
    outside = abs(children)>limit;
    children(outside) = limit*(2*rand(nnz(outside),1)-1);
    candidates = [pool;children];
    costs = [values;cost(children)];
    [score,index] = min(costs);
    best = candidates(index,:);
    trace(g) = score;
    pairs = randi(numel(costs),n-1,2);
    winners = pairs(:,1);
    swap = costs(winners)>costs(pairs(:,2));
    winners(swap) = pairs(swap,2);
    keep = [index;winners];
    pool = candidates(keep,:);
    values = costs(keep);
end
end
