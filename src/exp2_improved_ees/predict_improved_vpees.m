function B_pred = predict_improved_vpees(model, query_xyz)
%PREDICT_IMPROVED_VPEES 改进型电性等效源 (VP-EES) 任意空间场点三维磁场外推预测接口
%
%   B_pred = predict_improved_vpees(model, query_xyz)
%
%   严格遵守《五人团队分工与Agent辅助开发指南.md》第 2.3 节模型交接契约：
%   输入参数：
%       model     - 由 train_improved_vpees 训练生成的标准模型结构体
%       query_xyz - K x 3 目标预测点三维坐标矩阵 [x, y, z] (单位: m，SI制)
%
%   输出参数：
%       B_pred    - K x 3 预测三分量扰动磁感应强度矩阵 [Bx, By, Bz] (单位: T，SI制)

    this_dir = fileparts(mfilename('fullpath'));
    internal_dir = fullfile(this_dir, 'internal');
    if isempty(strfind(path, internal_dir)) %#ok<STREMP>
        addpath(internal_dir);
    end

    if nargin < 2
        error('predict_improved_vpees:InvalidInput', '必须同时提供 model 结构体与 query_xyz 坐标矩阵。');
    end
    if ~isstruct(model) || ~isfield(model, 'params')
        error('predict_improved_vpees:InvalidModel', 'model 缺少标准 params 字段。');
    end

    query_xyz = double(query_xyz);
    if size(query_xyz, 2) ~= 3
        error('predict_improved_vpees:InvalidQueryPts', 'query_xyz 必须为 K x 3 坐标矩阵 [x, y, z]。');
    end

    [~, Bx, By, Bz] = vpees_forward_kernel(query_xyz, model.params, model.params.current_A);
    B_pred = [Bx, By, Bz];
end
