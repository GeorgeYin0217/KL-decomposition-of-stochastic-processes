function plot_avg_autoR_t(X_t_samples,f_s)
    % 输入：X_t_samples - n x N 矩阵，n 为样本数，N 为时间点数
    % 输出：绘制平均自协方差函数图，0 时刻标注数值
    
    % 获取样本矩阵维度
    [n, N] = size(X_t_samples);
    
    % 计算协方差矩阵
    cov_matrix = (X_t_samples' * X_t_samples) / (n - 1);
    
    % 初始化存储所有平移后的协方差函数
    cov_funcs = zeros(N, 2*N-1);
    
    % 提取每行的协方差函数并平移
    for i = 1:N
        cov_row = cov_matrix(i, :);
        start_idx = N - (i - 1);
        end_idx = start_idx + N - 1;
        cov_funcs(i, start_idx:end_idx) = cov_row;
    end
    
    % 计算集合平均
    mean_cov_func = mean(cov_funcs, 1);
    
    % 生成时间轴，0 时刻在中间
    tau = 1/f_s; % 时间间隔，可根据需要调整
    time_lags = (-(N-1):N-1) * tau;
    
    % 获取0时刻的协方差值
    zero_lag_idx = N; % 0 时刻对应的索引
    zero_lag_value = mean_cov_func(zero_lag_idx);
    
    % 绘制平均协方差函数
    figure;
    plot(time_lags, mean_cov_func, 'b-', 'LineWidth', 2);
    hold on;
    
    % 标注0时刻的协方差值
    text(0, zero_lag_value, sprintf('%.4e', zero_lag_value), ...
         'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center', ...
         'FontSize', 10, 'Color', 'black');
    
    % 添加图形设置
    grid on;
    xlabel('时间(s)');
    ylabel('平均自协方差');
    title('集合平均自协方差函数');
    hold off;
end