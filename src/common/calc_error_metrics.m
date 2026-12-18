function metrics = calc_error_metrics(B_calc,B_meas,A,B_true)
% RRE 对比观测，RE 对比无噪参考。未给真值时按无噪输入处理。
if nargin < 3
    A = [];
end
if nargin < 4 || isempty(B_true)
    B_true = B_meas;
end
validateattributes(B_calc,{'numeric'},{'real','nonempty','finite','ncols',3});
validateattributes(B_meas,{'numeric'},{'real','finite','size',size(B_calc)});
validateattributes(B_true,{'numeric'},{'real','finite','size',size(B_calc)});
restore = member2_internal_path(); %#ok<NASGU>
metrics = vpees_calc_metrics(B_calc,B_meas,A);
metrics.RRE = metrics.rel_error;
metrics.RE = norm(double(B_calc)-double(B_true),'fro') / max(norm(double(B_true),'fro'),realmin);
end
