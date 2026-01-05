function plot_NonGaussian_Samples_Atm(X_nonGaussian, unique_coords, grid_res, sample_idx_list)
% plot_NonGaussian_Samples_Atm
% 批量绘制非高斯样本（k×n）的二维插值热力图，统一色标，便于对比
%
% 输入参数：
%   X_nonGaussian   : k×n 矩阵（k 个样本，n 个空间点）
%   unique_coords   : n×2 坐标矩阵（每行 [x, y]）
%   grid_res        : 标量，插值网格分辨率（grid_res × grid_res）
%   sample_idx_list : 1×s 行向量（要绘制的样本序号，缺省为前 4 个或全部中前 4 个）
%
% 图中所有文字采用英文；使用“大气”色表

    %——检查与默认——%
    if size(unique_coords,2) ~= 2
        error('unique_coords 必须为 n×2');
    end
    [k, n] = size(X_nonGaussian);
    if size(unique_coords,1) ~= n
        error('X_nonGaussian 的列数必须与 unique_coords 行数一致');
    end
    if ~isscalar(grid_res) || grid_res < 2
        error('grid_res 必须为 >=2 的标量');
    end
    if nargin < 4 || isempty(sample_idx_list)
        sample_idx_list = 1:min(4, k);
    end
    sample_idx_list = sample_idx_list(:).';
    if any(sample_idx_list < 1 | sample_idx_list > k)
        error('sample_idx_list 存在越界序号');
    end

    %——自动边界与网格——%
    margin = 0.05;
    xmin = min(unique_coords(:,1)); xmax = max(unique_coords(:,1));
    ymin = min(unique_coords(:,2)); ymax = max(unique_coords(:,2));
    x_grid = linspace(xmin - margin, xmax + margin, grid_res);
    y_grid = linspace(ymin - margin, ymax + margin, grid_res);
    [Xg, Yg] = meshgrid(x_grid, y_grid);

    %——插值器模板——%
    F = scatteredInterpolant(unique_coords(:,1), unique_coords(:,2), zeros(n,1), ...
                             'natural', 'none');

    %——预估统一色标（分位数抑制极端值）——%
    vals_for_clim = [];
    for si = sample_idx_list
        F.Values = X_nonGaussian(si, :).';
        Zi = F(Xg, Yg);
        vals_for_clim = [vals_for_clim; Zi(~isnan(Zi))]; %#ok<AGROW>
    end
    if isempty(vals_for_clim)
        warning('All interpolations returned NaN. Check grid range or points.');
        vmin = 0; vmax = 1;
    else
        vmin = quantile(vals_for_clim, 0.01);
        vmax = quantile(vals_for_clim, 0.99);
        if vmin == vmax
            vmin = min(vals_for_clim); vmax = max(vals_for_clim);
        end
    end

    %——大气色表——%
    base_cmap = [0, 0, 0.5;
                 0, 0.5, 1;
                 0.5, 1, 1;
                 0.9, 0.9, 0.5;
                 1, 0.5, 0;
                 1, 0, 0];
    atm_cmap  = interp1(linspace(0,1,size(base_cmap,1)), base_cmap, linspace(0,1,256));

    %——排版并绘制——%
    numS  = numel(sample_idx_list);
    ncols = ceil(sqrt(numS));
    nrows = ceil(numS / ncols);

    figure('Position',[100,100,1000,700]);
    tl = tiledlayout(nrows, ncols, 'Padding','compact', 'TileSpacing','compact');

    for jj = 1:numS
        si = sample_idx_list(jj);
        nexttile;

        F.Values = X_nonGaussian(si, :).';
        Zg = F(Xg, Yg);

        imagesc(x_grid, y_grid, Zg.');      % 注意转置
        set(gca,'YDir','normal'); axis equal tight
        colormap(gca, atm_cmap); clim([vmin, vmax]);

        title(sprintf('Sample %d', si), 'Interpreter','none');
        xlabel('X'); ylabel('Y');
    end

    % 统一颜色条
    cb = colorbar;
    cb.Layout.Tile = 'east';
    cb.Label.String = 'Value';
    title(tl, 'Non-Gaussian Samples (Burr II) — Interpolated Heatmaps');
end
