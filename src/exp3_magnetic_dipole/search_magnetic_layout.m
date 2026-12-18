function [best_locations, history] = search_magnetic_layout(objective,bounds,opts)
%SEARCH_MAGNETIC_LAYOUT 带非支配档案的多目标粒子群。
% 粒子的第一维编码偶极子数，剩余维度编码有序轴向位置。
% 档案同时最小化拟合相对误差和 log10(cond(F))。

arguments
    objective (1,1) function_handle
    bounds (1,2) double
    opts.mopso_count_range (1,2) double {mustBeInteger,mustBePositive} = [3,9]
    opts.mopso_swarm_size (1,1) double {mustBeInteger,mustBePositive} = 24
    opts.mopso_iterations (1,1) double {mustBeInteger,mustBePositive} = 24
    opts.mopso_archive_size (1,1) double {mustBeInteger,mustBePositive} = 48
    opts.mopso_error_slack (1,1) double {mustBeFinite,mustBeNonnegative} = 0.15
    opts.seed (1,1) double {mustBeInteger,mustBeNonnegative} = 2026
end
if opts.mopso_swarm_size < 4 || opts.mopso_archive_size < 4
    error('magnetic_hybrid:InvalidSwarmSize', '粒子数和档案容量均须至少为 4。');
end
count_range = opts.mopso_count_range;
if count_range(1) > count_range(2)
    error('magnetic_hybrid:InvalidCountRange', 'MOPSO 偶极子数量下界不能超过上界。');
end
n_sizes = diff(count_range) + 1;
span = diff(bounds);
min_spacing = 0.02*span / max(count_range(2)-1,1);
stream = RandStream('mt19937ar','Seed',opts.seed);
swarm = opts.mopso_swarm_size;
dimensions = count_range(2) + 1;
positions = rand(stream,swarm,dimensions);
for i = 1:min(swarm,n_sizes)
    count = count_range(1)+i-1;
    positions(i,1) = (i-0.5)/n_sizes;
    positions(i,2:count+1) = linspace(0,1,count);
end
velocity = zeros(size(positions));
person_positions = positions;
person_scores = inf(swarm,2);
archive_positions = zeros(0,dimensions);
archive_scores = zeros(0,2);
convergence = zeros(opts.mopso_iterations,3);

for iteration = 1:opts.mopso_iterations
    scores = zeros(swarm,2);
    for i = 1:swarm
        x = decode(positions(i,:),count_range,bounds,min_spacing);
        scores(i,:) = objective(x);
        % 零真值等退化输入下仍保持可排序的目标值。
        scores(i,:) = min(scores(i,:),realmax);
        dominates_old = dominates(scores(i,:),person_scores(i,:));
        incomparable = ~dominates(person_scores(i,:),scores(i,:)) && ...
            ~isequal(person_scores(i,:),scores(i,:));
        if dominates_old || (incomparable && rand(stream) < 0.5)
            person_positions(i,:) = positions(i,:);
            person_scores(i,:) = scores(i,:);
        end
    end

    [archive_positions,archive_scores] = update_archive( ...
        [archive_positions;positions], [archive_scores;scores], opts.mopso_archive_size);
    convergence(iteration,:) = [min(archive_scores,[],1),size(archive_scores,1)];
    spacing = crowding_distance(archive_scores);
    first = randi(stream,size(archive_scores,1),swarm,1);
    second = randi(stream,size(archive_scores,1),swarm,1);
    choose_second = spacing(second) > spacing(first);
    first(choose_second) = second(choose_second);
    leaders = archive_positions(first,:);

    inertia = 0.65 - 0.30*(iteration-1)/max(opts.mopso_iterations-1,1);
    velocity = inertia*velocity ...
        + 1.5*rand(stream,swarm,dimensions).*(person_positions-positions) ...
        + 1.5*rand(stream,swarm,dimensions).*(leaders-positions);
    velocity = max(-0.25,min(0.25,velocity));
    proposed = positions+velocity;
    velocity(proposed < 0 | proposed > 1) = 0;
    positions = max(0,min(1,proposed));

    % 少量重采样维度，让粒子跨过离散的偶极子数量区间。
    mutate = rand(stream,swarm,dimensions) < 0.08;
    positions(mutate) = rand(stream,nnz(mutate),1);
end

[archive_scores,order] = sortrows(archive_scores,[1,2]);
archive_positions = archive_positions(order,:);
threshold = archive_scores(1,1) + max(opts.mopso_error_slack*archive_scores(1,1),1e-12);
qualified = find(archive_scores(:,1) <= threshold);
[~,best] = min(archive_scores(qualified,2));
selected = qualified(best);
best_locations = decode(archive_positions(selected,:),count_range,bounds,min_spacing);
layouts = cell(size(archive_scores,1),1);
for i = 1:numel(layouts)
    layouts{i} = decode(archive_positions(i,:),count_range,bounds,min_spacing);
end
history = struct('pareto_objectives',archive_scores, 'pareto_locations_m',{layouts}, ...
    'selected_pareto_index',selected, 'accuracy_threshold',threshold, ...
    'convergence',convergence, 'seed',opts.seed);
end

function locations = decode(particle,count_range,bounds,min_spacing)
n_sizes = diff(count_range)+1;
count = min(count_range(2),count_range(1)+floor(particle(1)*n_sizes));
u = sort(particle(2:count+1));
free_length = diff(bounds)-(count-1)*min_spacing;
locations = bounds(1) + (0:count-1)*min_spacing + u*free_length;
end

function result = dominates(a,b)
result = all(a <= b) && any(a < b);
end

function [positions,scores] = update_archive(positions,scores,limit)
[scores,keep] = unique(scores,'rows','stable');
positions = positions(keep,:);
retain = true(size(scores,1),1);
for i = 1:size(scores,1)
    retain(i) = ~any(all(scores <= scores(i,:),2) & any(scores < scores(i,:),2));
end
positions = positions(retain,:);
scores = scores(retain,:);
if size(scores,1) > limit
    [~,order] = sort(crowding_distance(scores),'descend');
    positions = positions(order(1:limit),:);
    scores = scores(order(1:limit),:);
end
end

function distance = crowding_distance(scores)
distance = zeros(size(scores,1),1);
for column = 1:size(scores,2)
    [values,order] = sort(scores(:,column));
    distance(order([1,end])) = Inf;
    width = values(end)-values(1);
    if width > 0
        distance(order(2:end-1)) = distance(order(2:end-1)) + ...
            (values(3:end)-values(1:end-2))/width;
    end
end
end
