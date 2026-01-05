function plot_Animated_Samples_2D(X_t_samples, unique_coords, t, grid_res, idx_sample, params, fps)
%PLOT_ANIMATED_SAMPLES_2D 在同一窗口中播放时间序列样本的热力图动画（仅标题）
%
% 输入:
%   X_t_samples : M×num_samples×n 的样本数组
%   unique_coords : n×2 坐标
%   t : 1×M 或 M×1 的时间点
%   grid_res : 插值网格分辨率（如 200）
%   idx_sample : 选择绘制的样本序号（如 1）
%   params : 非高斯变换参数，传给 NonGaussianTransform_BurII
%   fps : 动画帧率（可选，默认 6）
%
% 说明:
%   - 只创建一个 figure，并在其上更新帧，实现流畅动画
%   - 标题为 'Time = xxx'，不绘制坐标轴标签/色条
%   - 使用 scatteredInterpolant 提升插值效率

% ---------------- 参数与维度检查 ----------------
if nargin < 7 || isempty(fps), fps = 6; end
assert(size(unique_coords,2)==2, 'unique_coords 应为 n×2');
M = size(X_t_samples,1);
assert(M == numel(t), 'X_t_samples 的第一维应与时间点数一致。');
n = size(unique_coords,1);
assert(size(X_t_samples,3)==n, 'X_t_samples 的第三维应等于节点数 n。');

% ---------------- 预生成插值网格 ----------------
margin = 0.05; % 边界外扩
xmin = min(unique_coords(:,1)); xmax = max(unique_coords(:,1));
ymin = min(unique_coords(:,2)); ymax = max(unique_coords(:,2));
x_grid = linspace(xmin - margin, xmax + margin, grid_res);
y_grid = linspace(ymin - margin, ymax + margin, grid_res);
[Xg, Yg] = meshgrid(x_grid, y_grid);

% ---------------- 准备插值器（第一次初始化，后续只改值） ----------------
% 先用首帧数据构建 F，并得到首帧 Z
x0 = squeeze(X_t_samples(1, idx_sample, :)).';
x0 = NonGaussianTransform_BurII(x0, params, 1);
F  = scatteredInterpolant(unique_coords(:,1), unique_coords(:,2), x0(:), 'natural', 'none');
Z  = F(Xg, Yg);

% 自定义 colormap（与你原函数一致）
custom_cmap1 = [0, 0, 0.5; 0, 0.5, 1; 0.5, 1, 1; 0.9, 0.9, 0.5; 1, 0.5, 0; 1, 0, 0];
custom_cmap = interp1(linspace(0, 1, size(custom_cmap1,1)), custom_cmap1, linspace(0, 1, 256));

% 自定义风格
% 数据范围（按你的图例 0 ~ 31.6）
vmin = 0;
vmax = 30;
% 颜色控制点对应的“物理值”位置（非均匀）：
% 说明：前段冷色很短；中间近白色用两条非常接近的断点压缩；后段暖色拉长
v_breaks = [0, 4.5, 8.0, 13.5, 14.3, 23.5, 31.6];   % ← 按需微调
stops = (v_breaks - vmin) / (vmax - vmin);         % 归一化到 [0,1]

% 每个断点对应的颜色（从深蓝→青→浅青→浅黄(近白)→橙→红）
% 颜色选得偏“土黄/沙色”，更贴近示例图
colors = [ 0.05 0.10 0.45;   % deep blue
           0.00 0.55 0.95;   % blue-cyan
           0.55 0.90 0.92;   % teal
           0.96 0.94 0.75;   % pale yellow (near white)
           0.96 0.94 0.75;   % (重复一遍，配合相邻断点压缩近白色区)
           1.00 0.62 0.25;   % orange
           0.80 0.05 0.05 ]; % red

% 生成 256 级色表（用 'pchip' 取得更平滑的过渡）
custom_cmap = interp1(stops, colors, linspace(0,1,256), 'pchip');
% 应用到当前图
colormap(custom_cmap);
clim([vmin, vmax]);    % 保证上述断点与实际数值对齐

% ---------------- 创建唯一图窗并初始化图像对象 ----------------
hFig = figure('Position',[100 100 720 600], 'Color', 'w');
hImg = imagesc(x_grid, y_grid, Z); %#ok<NASGU>
set(gca, 'YDir', 'normal');
axis equal; axis tight;
colormap(custom_cmap);
title(sprintf('Time = %.3f', t(1)), 'Interpreter', 'none');

% ---------------- 播放动画：逐帧更新 CData 与标题 ----------------
delay = 1 / fps;
for k = 1:M
    % 取第 k 帧数据并做非高斯变换
    xk = squeeze(X_t_samples(k, idx_sample, :)).';
    xk = NonGaussianTransform_BurII(xk, params, 1);

    % 更新插值器与网格值（只改 F.Values，避免重建）
    F.Values = xk(:);
    Z = F(Xg, Yg);

    % 刷新图像数据与标题
    set(findobj(gca,'Type','image'), 'CData', Z);
    title(sprintf('Time = %.3f', t(k)), 'Interpreter', 'none');

    drawnow;
    pause(delay);
end
end