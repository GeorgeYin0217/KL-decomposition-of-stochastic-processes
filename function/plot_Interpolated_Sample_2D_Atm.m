function plot_Interpolated_Sample_2D_Atm(current_sample, unique_coords, grid_res)
% PLOT_INTERPOLATED_SAMPLE_2D 绘制变形后点集的二维热力图（自动匹配插值网格）
%
% 输入参数：
%   current_sample: 节点值向量，size: [n, 1]
%   unique_coords: 已进行空间变换的二维点阵，size: [n, 2]
%   grid_res: 网格分辨率（grid_res x grid_res 网格）
%
% 输出：
%   使用 griddata 插值后绘制的热力图

% 检查维度
if length(current_sample) ~= size(unique_coords, 1)
    error('current_sample 的长度必须与 unique_coords 的行数匹配。');
end

% 获取变换后坐标范围（自动生成网格边界）
margin = 0.05; % 预留边缘
xmin = min(unique_coords(:,1)); xmax = max(unique_coords(:,1));
ymin = min(unique_coords(:,2)); ymax = max(unique_coords(:,2));

x_grid = linspace(xmin - margin, xmax + margin, grid_res);
y_grid = linspace(ymin - margin, ymax + margin, grid_res);
[X_grid, Y_grid] = meshgrid(x_grid, y_grid);

% 插值到网格上
Z_grid = griddata(unique_coords(:,1), unique_coords(:,2), current_sample, X_grid, Y_grid, 'natural');

% 自定义 colormap（大气风格）
custom_cmap1 = [0, 0, 0.5; 0, 0.5, 1; 0.5, 1, 1; 0.9, 0.9, 0.5; 1, 0.5, 0; 1, 0, 0];
custom_cmap = interp1(linspace(0, 1, size(custom_cmap1,1)), custom_cmap1, linspace(0, 1, 256));

% 自定义风格
% 数据范围（按你的图例 0 ~ 31.6）
% vmin = 0;
% vmax = 30;
% % 颜色控制点对应的“物理值”位置（非均匀）：
% % 说明：前段冷色很短；中间近白色用两条非常接近的断点压缩；后段暖色拉长
% v_breaks = [0, 4.5, 8.0, 13.5, 14.3, 23.5, 31.6];   % ← 按需微调
% stops = (v_breaks - vmin) / (vmax - vmin);         % 归一化到 [0,1]
% 
% % 每个断点对应的颜色（从深蓝→青→浅青→浅黄(近白)→橙→红）
% % 颜色选得偏“土黄/沙色”，更贴近示例图
% colors = [ 0.05 0.10 0.45;   % deep blue
%            0.00 0.55 0.95;   % blue-cyan
%            0.55 0.90 0.92;   % teal
%            0.96 0.94 0.75;   % pale yellow (near white)
%            0.96 0.94 0.75;   % (重复一遍，配合相邻断点压缩近白色区)
%            1.00 0.62 0.25;   % orange
%            0.80 0.05 0.05 ]; % red
% 
% % 生成 256 级色表（用 'pchip' 取得更平滑的过渡）
% custom_cmap = interp1(stops, colors, linspace(0,1,256), 'pchip');
% % 应用到当前图
% colormap(custom_cmap);
% clim([vmin, vmax]);    % 保证上述断点与实际数值对齐

% 绘图
figure('Position', [100, 100, 600, 500]);
imagesc(x_grid, y_grid, Z_grid);
set(gca, 'YDir', 'normal');

colormap(gca, custom_cmap);
colorbar;

% xlabel('X');
% ylabel('Y');
% title('空间变换后的点集热力图');

axis equal;
axis tight;
end
