function plot_Interpolated_Sample_2D_advance(current_sample, unique_coords, grid_res)
% PLOT_INTERPOLATED_SAMPLE_2D_ATM  绘制经空间变换后的点集二维热力图（自动剔除空白区域）
%
%   plot_Interpolated_Sample_2D_Atm(current_sample, unique_coords, grid_res)
%
%   输入参数
%   ----------
%   current_sample : n×1 向量，节点（或像素）对应的标量值
%   unique_coords  : n×2 矩阵，每行给出节点在平面上的坐标 [x, y]
%   grid_res       : 插值网格分辨率（生成 grid_res × grid_res 网格）
%
%   功能
%   ----
%   * 使用 natural 方法插值到规则网格；
%   * 计算数据点的凸包，将凸包外区域置为 NaN，使其在图中透明；
%   * 使用自定义“大气”渐变色表进行着色。
%
%   示例
%   ----
%   plot_Interpolated_Sample_2D_Atm(values, coords, 200);

    %% —— 1. 参数检查 ——
    if length(current_sample) ~= size(unique_coords, 1)
        error('current_sample 的长度必须与 unique_coords 的行数一致。');
    end
    if grid_res < 2
        error('grid_res 必须大于 1。');
    end

    %% —— 2. 构建插值网格 ——
    margin = 0.05;  % 预留 5% 边界
    xmin   = min(unique_coords(:,1));  xmax = max(unique_coords(:,1));
    ymin   = min(unique_coords(:,2));  ymax = max(unique_coords(:,2));

    x_grid = linspace(xmin - margin, xmax + margin, grid_res);
    y_grid = linspace(ymin - margin, ymax + margin, grid_res);
    [Xg, Yg] = meshgrid(x_grid, y_grid);

    %% —— 3. 插值并剔除凸包外区域 ——
    Zg = griddata(unique_coords(:,1), unique_coords(:,2), ...
                  current_sample, Xg, Yg, 'natural');

    % 计算凸包并生成掩码
    hull_idx  = convhull(unique_coords(:,1), unique_coords(:,2));
    in_hull   = inpolygon(Xg, Yg, unique_coords(hull_idx,1), unique_coords(hull_idx,2));
    Zg(~in_hull) = NaN;   % 凸包外设为 NaN（透明）

    %% —— 4. 自定义“大气”色表 ——
    base_cmap = [0, 0, 0.5;
                 0, 0.5, 1;
                 0.5, 1, 1;
                 0.9, 0.9, 0.5;
                 1, 0.5, 0;
                 1, 0, 0];
    atm_cmap  = interp1(linspace(0,1,size(base_cmap,1)), base_cmap, linspace(0,1,256));

    %% —— 5. 绘制热力图 ——
    figure('Position', [100, 100, 640, 520]);
    hImg = imagesc(x_grid, y_grid, Zg);
    set(gca, 'YDir', 'normal');        % 保持 y 轴朝上
    set(hImg, 'AlphaData', ~isnan(Zg));% NaN 区域透明

    colormap(gca, atm_cmap);
    colorbar;

    xlabel('X');
    ylabel('Y');
    % title('空间变换后点集二维热力图');
    axis equal;
    axis tight;
end
