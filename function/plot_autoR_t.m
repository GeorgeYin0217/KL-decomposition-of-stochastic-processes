function [mean_X_t, mean_square_X_t, variance_X_t, R_xy_t_ave] = plot_autoR_t(X_t_samples, f_s,idx1,idx2)
% 输入:
%   X_t_samples - 随机过程样本数据，尺寸为 (n_processes x num_samples x n_time_points)
%   f_s         - 采样频率 (Hz)
% 输出:
% 1) mean_X_t(i,:)        => 第 i 个过程的均值(随时间的变化)
% 2) mean_square_X_t(i,:) => 第 i 个过程的均方(随时间)
% 3) variance_X_t(i,:)    => 第 i 个过程的方差(随时间)
% 4) R_xy_t_ave{i,j}    => 第 i 和第 j 个过程的互相关函数“集合平均”(tau >= 0) 向量
% ----------------------- 1) 获取数据维度并分配存储空间 -----------------------
n_processes = size(X_t_samples, 1);  % 随机过程数
num_samples = size(X_t_samples, 2);  % 样本数
n_time_points = size(X_t_samples, 3);  % 时间点数
dt = 1/f_s; % 时间步长
% 1.1) 分配每个过程在时间轴上的量
mean_X_t        = zeros(n_processes, n_time_points);
mean_square_X_t = zeros(n_processes, n_time_points);
variance_X_t    = zeros(n_processes, n_time_points);
% 1.2) 互相关函数 cell 数组 (n_processes x n_processes)
R_xy_t_ave = cell(n_processes, n_processes);
% ----------------------- 2) 计算统计量和自相关/互相关函数 -----------------------
mean_X_t = mean(X_t_samples, 2); % (n_processes x 1 x n_time_points)
for i = 1:n_processes
    % 2.1) 提取第 i 个随机过程的所有样本
    X_i = squeeze(X_t_samples(i, :, :));  % (num_samples x n_time_points)
    % 2.2) 计算均值、均方和方差
    meanVal       = mean(X_i,1);       % 均值
    mean_square_X_t(i, :) = mean(X_i.^2, 1);    % 均方
    variance_X_t(i, :)    =  var(X_i, 0, 1);   % 方差
    mean_X_t(i, :)        = meanVal;  % 保存均值
    % 2.3) 计算互相关函数 R_xy_t_ave{i,j}
    for j = 1:n_processes
        X_j = squeeze(X_t_samples(j, :, :));
        R_eval = X_i'*X_j./num_samples;
        n_ave = size(R_eval, 1);  % = n_time_points
        tmp_R_t_ave = zeros(1, n_ave);

        for k = 0 : n_ave - 1
            diag_elements_1 = diag(R_eval,  k);  % R_i 主对角线右上第 k 条
            diag_elements_2 = diag(R_eval, -k);  % R_i 主对角线左下第 k 条
            sum_diag = sum(diag_elements_1) + sum(diag_elements_2);
            tmp_R_t_ave(k+1) = sum_diag / (2*(n_ave - k));
        end
        R_xy_t_ave{i, j} = tmp_R_t_ave;  % Store as a vector in the cell array
    end
end


    % ----------------------- 3) 构造时间向量 -----------------------
    time_points = 1:n_time_points;
    time = time_points / f_s;  % 时间向量 (秒)
    lag_indices = -(n_time_points - 1)/2 : (n_time_points - 1)/2;
    tau = lag_indices * dt; % 对称延迟时间向量
    n_tau = length(tau);
    mid = ceil(n_tau/2);
    tau = [tau(1:mid), 0, tau(mid+1:end)]; % 插入 tau = 0

    % ----------------------- 4) 绘制自相关和互相关函数 -----------------------

    figure('Name', sprintf('Corr R_{%d%d}(tau)', i, j), 'NumberTitle', 'off');

    % 提取 R_ij(tau) for tau >= 0
    R_positive_lags = R_xy_t_ave{idx1, idx2}';

    % 构建对称的 R_ij(tau)
    R_at_zero = R_positive_lags(1);
    R_strictly_positive = R_positive_lags(2:end/2+1);
    R_strictly_negative = flip(R_strictly_positive);
    R_symmetric = [R_strictly_negative; R_at_zero; R_strictly_positive];

    % 绘图
    plot(tau, R_symmetric, 'b-', 'LineWidth', 1.5);
    hold on;
    plot(0, R_at_zero, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 6);
    text(0, R_at_zero, sprintf(' R(0)=%.5f', R_at_zero), ...
        'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left', ...
        'FontSize', 10, 'Color', 'r');
    vline(0, 'k--');
    hold off;

    xlabel('Time Lag \tau (s)', 'FontSize', 12);
    ylabel(sprintf('R_{%d%d}(\\tau)', i, j), 'FontSize', 12);
    if i == j
        title(sprintf('Autocorrelation Function for Process %d', i), 'FontSize', 14);
    else
        title(sprintf('Cross-Correlation between Process %d and %d', i, j), 'FontSize', 14);
    end
    grid on;
    xlim([min(tau), max(tau)]);
    legend('Estimated R(\tau)', 'R(0)', 'Location', 'best');
  

    % % ----------------------- 5) 绘制第一个样本组的时程曲线 -----------------------
    % first_sample = squeeze(X_t_samples(:, 1, :));  % (n_processes x n_time_points)
    % colors = lines(n_processes);
    % 
    % for i = 1:n_processes
    %     figure('Name', sprintf('Sample 1 - Process %d', i), 'NumberTitle', 'off');
    %     plot(time, first_sample(i, :), 'LineWidth', 1.2, 'Color', colors(i, :));
    %     xlabel('Time (s)', 'FontSize', 12);
    %     ylabel('Amplitude', 'FontSize', 12);
    %     title(sprintf('Time History for Sample 1, Process %d', i), 'FontSize', 14);
    %     grid on;
    % end

    % --- 辅助函数：绘制垂直线 ---
    function h = vline(x, style)
        y_lim = ylim;
        h = plot([x x], y_lim, style);
    end
end