function label = exp4_depth_label(depth)
% 标准数据文件名的正高度带显式加号（如 z+15）。
label = string(sprintf('%+d', depth));
end
