function hFig = plot_mesh_with_nodes_GLL(coordinates, elements, unique_coords)
% PLOT_MESH_WITH_NODES 绘制网格及节点分布图
%   hFig = plot_mesh_with_nodes(coordinates, elements, unique_coords)
%
%   输入参数：
%     coordinates   - nNodes×2 顶点物理坐标矩阵，每行 [x, y]
%     elements      - nVertsPerElem×nElems 单元连通性矩阵，每列为单元顶点索引
%     unique_coords - nUnique×2 唯一节点坐标，每行 [x, y]
%
%   输出参数：
%     hFig          - MATLAB Figure 对象句柄

% 创建新图形窗口并保持绘图
hFig = figure('Name', '网格及节点分布', 'NumberTitle', 'off');
hold on;

% 1. 绘制所有单元（每个单元填充并画边框）
nElems = size(elements, 2);
for i = 1:nElems
    % 获取当前单元的节点全局坐标
    nodeIdx = elements(:, i);
    verts = coordinates(nodeIdx, :);  % nVertsPerElem×2

    % 填充单元区域并设置透明度
    patch(verts(:,1), verts(:,2), 'c', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
    % 绘制单元边框（闭合多边形）
    line([verts(:,1); verts(1,1)], [verts(:,2); verts(1,2)], ...
         'Color', 'k', 'LineWidth', 1);
end

% 2. 绘制唯一节点并标记索引
scatter(unique_coords(:,1), unique_coords(:,2), 36, 'b', 'filled', 'MarkerEdgeColor', 'k');

% 3. 在节点旁添加编号文本
nUnique = size(unique_coords, 1);
for i = 1:nUnique
    text(unique_coords(i,1), unique_coords(i,2), sprintf('%d', i), ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
         'FontSize', 10, 'FontWeight', 'bold');
end

% 4. 设置图形属性
axis equal;           % 坐标轴等比例
xlabel('x');          % x 轴标签
ylabel('y');          % y 轴标签
title('节点分布与网格');
grid on;             % 添加网格线
box on;              % 显示边框

hold off;
end
