function [xyz, B] = exp4_read_field(filename, depth)
% 读取标准六列三维扰动磁场数据表，并统一对齐为 meshgrid 行顺序。
arguments
    filename (1,1) string
    depth (1,1) double
end
names = ["x_m", "y_m", "z_m", "Bx_T", "By_T", "Bz_T"];
assert(isfile(filename), "exp4:MissingField", "Missing field CSV: %s", filename)
input = readtable(filename, 'VariableNamingRule', 'preserve', 'TextType', 'string');
assert(isequal(string(input.Properties.VariableNames), names), ...
    "exp4:BadHeader", "Invalid field CSV header: %s", filename)
assert(all(varfun(@isnumeric, input, 'OutputFormat', 'uniform')), ...
    "exp4:BadField", "All six field columns must be numeric: %s", filename)
values = table2array(input);
assert(isreal(values) && all(isfinite(values), 'all'), ...
    "exp4:BadField", "NaN, Inf, or complex field values: %s", filename)
[X,Y] = meshgrid(-40:2:40);
xyz = [X(:), Y(:), repmat(depth, numel(X), 1)];
assert(height(input) == size(xyz,1), "exp4:BadGrid", "Expected 1681 rows: %s", filename)
% 只容许 CSV 小数格式引入的偏差，无需插值。
gridXY = round(values(:,1:2)/2)*2;
assert(all(abs(values(:,1:2)-gridXY) <= 1e-7, 'all') && ...
    all(abs(values(:,3)-depth) <= 1e-7), ...
    "exp4:BadGrid", "Coordinates are off the standard grid: %s", filename)
[found, row] = ismember(xyz(:,1:2), gridXY, 'rows');
assert(all(found), "exp4:BadGrid", "Missing or duplicate sample coordinates: %s", filename)
B = values(row,4:6);
end
