function [coils, normals] = read_ees_coils(filename)
% 读取 SI 线圈参数表，并返回右手定则的正轴法向。
arguments
    filename (1,1) string
end
assert(isfile(filename), "exp4:MissingCoils", "Missing coil CSV: %s", filename)
coils = readtable(filename,'VariableNamingRule','preserve','TextType','string');
names = ["loop_id","axis_type","center_x_m","center_y_m","center_z_m","radius_m","current_A"];
assert(isequal(string(coils.Properties.VariableNames),names) && height(coils)>0, ...
    "exp4:BadCoils", "Invalid coil CSV header or empty coil list: %s", filename)
assert(all(varfun(@isnumeric,coils(:,3:7),'OutputFormat','uniform')), ...
    "exp4:BadCoils", "Coil locations, radii and currents must be numeric: %s", filename)
values = table2array(coils(:,3:7));
assert(isreal(values) && all(isfinite(values),'all') && all(coils.radius_m>0), ...
    "exp4:BadCoils", "Invalid geometric parameters or currents: %s", filename)
ids = string(coils.loop_id);
assert(~any(ismissing(ids)) && all(strlength(strtrim(ids))>0) && ...
    (~isnumeric(coils.loop_id) || all(isfinite(coils.loop_id))) && numel(unique(ids))==height(coils), ...
    "exp4:BadCoils", "Coil IDs must be nonempty and unique: %s", filename)
[valid, whichAxis] = ismember(string(coils.axis_type),["X","Y","Z"]);
assert(all(valid), "exp4:BadCoils", "Axis must be X, Y or Z: %s", filename)
normals = eye(3);
normals = normals(whichAxis,:);
end
