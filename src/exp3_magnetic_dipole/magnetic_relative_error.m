function re = magnetic_relative_error(prediction, reference)
%MAGNETIC_RELATIVE_ERROR 三分量合并后的相对 L2 误差（比例）。
denominator = norm(reference(:));
residual = norm(prediction(:) - reference(:));
if denominator > 0
    re = residual / denominator;
elseif residual == 0
    re = 0;
else
    re = Inf;
end
end
