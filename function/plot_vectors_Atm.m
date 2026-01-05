function plot_vectors_Atm(v, range, max_vectors )
    % 输入：
    % v: n*2 矩阵，每行是一个矢量 [u, v]
    % range: 正方形的边长
    % max_rate: 绘制比例
    
    % 获取矢量数量
    num_nodes = size(v, 1);
    
    % 确定绘制网格的大小（尽量接近正方形）
    grid_size = ceil(sqrt(max_vectors)); % 网格边长，例如 10x10 网格
    total_grid_points = grid_size * grid_size;
    
    % 生成均匀的网格点
    [X, Y] = meshgrid(linspace(0, range, grid_size));
    X = X(:); % 展平为向量
    Y = Y(:);
    
    % 如果 num_nodes > total_grid_points，均匀采样 v
    if num_nodes > total_grid_points
        step = floor(num_nodes / total_grid_points);
        idx = 1:step:num_nodes;
        idx = idx(1:total_grid_points); % 确保索引数量匹配网格点
    else
        % 如果 num_nodes <= total_grid_points，直接使用所有点
        idx = 1:min(num_nodes, total_grid_points);
    end
    
    % 提取采样的坐标和对应的矢量
    X_sample = X(1:length(idx));
    Y_sample = Y(1:length(idx));
    U = v(idx, 1); % x 分量
    V = v(idx, 2); % y 分量
    
    % 绘制矢量场
    figure;
    quiver(X_sample, Y_sample, U, V, 'b', 'LineWidth', 1.5);
    axis([0 range 0 range]); % 设置正方形范围
    axis square; % 保持正方形比例
    title('Vector Field');
    % xlabel('X');
    % ylabel('Y');
    grid on;
end