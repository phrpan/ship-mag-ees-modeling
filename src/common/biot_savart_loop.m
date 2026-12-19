function [A,Bx,By,Bz] = biot_savart_loop(pts_xyz,loops,currents)
% 单位电流矩阵按 [Ax;Ay;Az] 排列。中心、半径、电流分别以 m、m、A 表示。
% 调用三轴载流圆环第一、二类完全椭圆积分向量化闭式算子。
validateattributes(pts_xyz,{'numeric'},{'real','finite','ncols',3});
if nargin < 3
    currents = [];
end
if ~isempty(currents)
    validateattributes(currents,{'numeric'},{'real','vector','finite'});
end
restore = common_internal_path(); %#ok<NASGU>
if nargout <= 1
    A = vpees_biot_savart_loop(pts_xyz,loops,currents);
else
    [A,Bx,By,Bz] = vpees_biot_savart_loop(pts_xyz,loops,currents);
end
end
