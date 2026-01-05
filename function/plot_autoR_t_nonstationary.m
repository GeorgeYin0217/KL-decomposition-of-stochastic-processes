function [mean_X_t, mean_square_X_t, variance_X_t, R_xy_samples] = plot_autoR_t_nonstationary(X_t_samples, R_theory, process_idx_1, process_idx_2)
% 输入:
%   X_t_samples    - 随机过程样本数据，尺寸为 (n_processes x num_samples x n_time_points)
%   R_theory       - 理论相关函数 cell 数组，尺寸为 (n_processes x n_processes)，
%                    每个 cell 为 (n_time_points x n_time_points) 的矩阵
%   process_idx_1  - 第一个过程的索引，用于绘图
%   process_idx_2  - 第二个过程的索引，用于绘图
% 输出:
%   mean_X_t       - 每个过程的均值，随时间变化 (n_processes x n_time_points)
%   mean_square_X_t- 每个过程的均方，随时间变化 (n_processes x n_time_points)
%   variance_X_t   - 每个过程的方差，随时间变化 (n_processes x n_time_points)
%   R_xy_samples   - 样本相关函数矩阵的 cell 数组 (n_processes x n_processes)，
%                    每个 cell 为 (n_time_points x n_time_points) 的矩阵

% ----------------------- 1) 获取数据维度并分配存储空间 -----------------------
n_processes = size(X_t_samples, 1);   % 随机过程数
num_samples = size(X_t_samples, 2);   % 样本数
n_time_points = size(X_t_samples, 3); % 时间点数

% 分配统计量存储空间
mean_square_X_t = zeros(n_processes, n_time_points);
variance_X_t    = zeros(n_processes, n_time_points);

% 样本相关函数矩阵 cell 数组
R_xy_samples = cell(n_processes, n_processes);

% ----------------------- 2) 计算统计量和样本相关函数矩阵 -----------------------
% 计算每个时间点的均值并中心化数据
mean_X_t = squeeze(mean(X_t_samples, 2)); % (n_processes x n_time_points)

for i = 1:n_processes
    % 计算均方和方差
    X_i = squeeze(X_t_samples(i, :, :)); % (num_samples x n_time_points)
    mean_square_X_t(i, :) = mean(X_i.^2, 1); % 均方
    variance_X_t(i, :) = mean_square_X_t(i, :) - mean_X_t(i, :).^2; % 方差
    
    % 计算样本相关函数矩阵
    for j = 1:n_processes
        X_j = squeeze(X_t_samples(j, :, :)); % (num_samples x n_time_points)
        % 计算 R_ij(t_m, t_n) = (1/num_samples) * X_i' * X_j
        R_xy_samples{i, j} = (X_i' * X_j) / num_samples; % (n_time_points x n_time_points)
    end
end

% ----------------------- 3) 绘制相对误差三维图 -----------------------
% 提取指定过程对的样本和理论相关函数矩阵
R_samples_ij = R_xy_samples{process_idx_1, process_idx_2}; % (n_time_points x n_time_points)
R_theory_ij = R_theory{process_idx_1, process_idx_2};     % (n_time_points x n_time_points)

% 计算相对误差
epsilon = 1e-10; % 避免分母为零
relative_error = abs(R_samples_ij - R_theory_ij) ./ (abs(R_theory_ij) + epsilon);

% 创建时间点索引网格
[T1, T2] = meshgrid(1:n_time_points, 1:n_time_points);

% 绘制三维图
figure('Name', sprintf('Relative Error R_{%d%d}', process_idx_1, process_idx_2), 'NumberTitle', 'off');
surf(T1, T2, relative_error);
xlabel('Time Index t_m', 'FontSize', 12);
ylabel('Time Index t_n', 'FontSize', 12);
zlabel('Relative Error', 'FontSize', 12);
title(sprintf('Relative Error between Sample and Theoretical R_{%d%d}', process_idx_1, process_idx_2), 'FontSize', 14);
colorbar; % 添加颜色条
grid on;

end