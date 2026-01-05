function plot_Interpolated_Sample_2D(current_sample, unique_coords, coordinates, adjust_elems, interp_method)
% PLOT_INTERPOLATED_SAMPLE_2D 绘制二维随机过程样本的插值图，支持三角形或四边形网格
%
% 输入参数：
%   current_sample: 节点值向量
%   unique_coords: 唯一坐标点矩阵，size: [n, 2]
%   coordinates: 网格节点坐标矩阵，size: [s, 2]
%   adjust_elems: 元素连接矩阵，size: [3 or 4, m]（每列表示一个三角形或四边形的节点索引）
%   interp_method: 插值方法 ('linear', 'natural', 'nearest' 等) - 可选
%
% 输出：
%   插值后的二维图形（三角形网格使用 trisurf，四边形网格使用 patch）

% 设置默认插值方法
if nargin < 6
    interp_method = 'linear';
end


% 使用 scatteredInterpolant 进行插值
F = scatteredInterpolant(unique_coords(:,1), unique_coords(:,2), current_sample', ...
                        interp_method, 'nearest');

% 计算网格节点值
node_values = F(coordinates(:,1), coordinates(:,2));

% 判断网格类型（三角形或四边形）
num_nodes_per_elem = size(adjust_elems, 1); % 每个元素的节点数

% 绘图
figure;
if num_nodes_per_elem == 3
    % 三角形网格：使用 trisurf
    trisurf(adjust_elems', coordinates(:,1), coordinates(:,2), node_values, ...
                'EdgeColor', 'none');
    shading interp; % 平滑着色
elseif num_nodes_per_elem == 4
    % 四边形网格：使用 patch
    patch('Faces', adjust_elems', 'Vertices', coordinates, 'FaceVertexCData', node_values, ...
          'FaceColor', 'interp', 'EdgeColor', 'none');
else
    error('Unsupported element type: adjust_elems must have 3 or 4 rows per element.');
end

% 设置图形属性
% 自定义 colormap（大气风格）
custom_cmap1 = [0, 0, 0.5; 0, 0.5, 1; 0.5, 1, 1; 0.9, 0.9, 0.5; 1, 0.5, 0; 1, 0, 0];
custom_cmap = interp1(linspace(0, 1, size(custom_cmap1,1)), custom_cmap1, linspace(0, 1, 256));
colormap(gca, custom_cmap);
% colormap(jet); % 使用 jet 颜色映射
colorbar; % 显示颜色条
% xlabel('X'); % x 轴标签
% ylabel('Y'); % y 轴标签
% title('Interpolated Values - Sample '); % 标题
view(2); % 二维俯视视角
axis equal tight; % 等比例坐标轴，紧凑显示
grid on; % 显示网格
end