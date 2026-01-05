function centroids_transformed = apply_swirl_transform_Atm(centroids, t_para)
% 将二维点集映射为漩涡状形态，并保持在原始边界范围内
%
% 输入：
%   centroids : n×2 的点阵，每行一个点 [x, y]
%   t_para    : [a, b]，a 为旋转强度，b 为半径压缩强度
%
% 输出：
%   centroids_transformed : n×2 的变换后点阵，归一化至原边界范围内

    a = t_para(1);
    b = t_para(2);

    % 原始范围
    xmin = min(centroids(:,1));
    xmax = max(centroids(:,1));
    ymin = min(centroids(:,2));
    ymax = max(centroids(:,2));

    % 中心化坐标
    x0 = centroids(:,1);
    y0 = centroids(:,2);
    x_center = (xmax + xmin) / 2;
    y_center = (ymax + ymin) / 2;
    x_shifted = x0 - x_center;
    y_shifted = y0 - y_center;

    % 极坐标转换
    [theta, rho] = cart2pol(x_shifted, y_shifted);

    % 应用螺旋变换
    theta_new = theta + a * rho;
    rho_new = rho .* (1 - b * rho);

    % 转回笛卡尔坐标
    [x1, y1] = pol2cart(theta_new, rho_new);

    % 平移回中心
    x1 = x1 + x_center;
    y1 = y1 + y_center;

    % 归一化处理（将变换后点压缩到原始范围）
    x1 = rescale(x1, xmin, xmax);
    y1 = rescale(y1, ymin, ymax);

    centroids_transformed = [x1, y1];
end
