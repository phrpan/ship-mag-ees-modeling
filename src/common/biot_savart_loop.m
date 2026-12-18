function [A,Bx,By,Bz] = biot_savart_loop(pts_xyz,loops,currents)
% 单位电流矩阵按 [Ax;Ay;Az] 排列。中心、半径、电流分别以 m、m、A 表示。
% 复用组长模块的三轴椭圆积分实现，避免两套公式随版本分化。
validateattributes(pts_xyz,{'numeric'},{'real','finite','ncols',3});
if nargin < 3
    currents = [];
end
if ~isempty(currents)
    validateattributes(currents,{'numeric'},{'real','vector','finite'});
end
restore = member2_internal_path(); %#ok<NASGU>
if nargout <= 1
    A = vpees_biot_savart_loop(pts_xyz,loops,currents);
else
    [A,Bx,By,Bz] = vpees_biot_savart_loop(pts_xyz,loops,currents);
end
end
