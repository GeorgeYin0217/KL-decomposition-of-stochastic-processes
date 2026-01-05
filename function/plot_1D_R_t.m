function R_t_ave = plot_1D_R_t(X_t_samples, f_s)
    % 输入参数：
    %   X_t_samples:  样本矩阵 (num_samples x n)
    %   f_s:          采样频率

    % 获取样本数量和时间点数量
    [num_samples, n] = size(X_t_samples);

    % 计算均值、均方值和方差
    mean_X_t = mean(X_t_samples, 1);  % 计算均值
    mean_square_X_t = mean(X_t_samples.^2, 1);  % 计算均方值
    variance_X_t = mean_square_X_t - mean_X_t.^2;  % 计算方差 (结果为 1×n 向量)

    % 计算相关函数
    R_t = (X_t_samples' * X_t_samples) / num_samples;

    % 计算相关函数的集合平均
    n_ave = size(R_t, 1);
    R_t_ave = zeros(1, n_ave);  % 相关函数的集合平均
    for k = 0:n_ave-1
        diag_elements_1 = diag(R_t, k);  % 获取第 k 条对角线元素
        diag_elements_2 = diag(R_t, -k);
        sum_diag = sum(diag_elements_1) + sum(diag_elements_2);  % 对角线元素求和
        R_t_ave(k+1) = sum_diag / (2 * (n_ave - k));  % 求平均值
    end

    % 设置时间点数组 (假设包含 n 个时间点)
    time_points = 1:n;                % 时间点索引
    time = time_points / f_s;         % 根据采样频率计算时间 (单位：秒)

    %% 统计特征绘图
    figure;
    subplot(3, 1, 1);
    plot(time, mean_X_t, 'LineWidth', 1.5);
    title('均值 (Mean)', 'FontSize', 12);
    xlabel('时间 (s)', 'FontSize', 10);
    ylabel('均值', 'FontSize', 10);
    grid on;

    subplot(3, 1, 2);
    plot(time, mean_square_X_t, 'LineWidth', 1.5);
    title('均方值 (Mean Square Value)', 'FontSize', 12);
    xlabel('时间 (s)', 'FontSize', 10);
    ylabel('均方值', 'FontSize', 10);
    grid on;

    subplot(3, 1, 3);
    plot(time, variance_X_t, 'LineWidth', 1.5);
    title('方差 (Variance)', 'FontSize', 12);
    xlabel('时间 (s)', 'FontSize', 10);
    ylabel('方差', 'FontSize', 10);
    grid on;

    %% 绘制相关函数中间行的时程
    figure;
    plot(time, R_t_ave, 'LineWidth', 1.5);
    hold on;

    % 标注第一个点的纵坐标
    first_point_time = time(1);
    first_point_value = R_t_ave(1);
    plot(first_point_time, first_point_value, 'ro', 'MarkerSize', 8, 'DisplayName', sprintf('均方值: %.4f', first_point_value));
    text(first_point_time, first_point_value, sprintf('  %.4f', first_point_value), 'VerticalAlignment', 'bottom', 'FontSize', 10);

    hold off;
    title('相关函数集合平均', 'FontSize', 12);
    xlabel('时间 (s)', 'FontSize', 10);
    ylabel('相关系数', 'FontSize', 10);
    legend('show');
    grid on;

    %% 绘制前 5 个模拟样本的 3D 时程图
    figure;
    hold on;  % 保持当前图形
    colors = lines(20);  % 生成 20 种颜色 (可选)

    for n = 1:5
        y = n;  % 为每个样本分配一个唯一的 y 轴位置
        plot3(time, y * ones(size(time)), X_t_samples(n, :), 'Color', colors(n, :), 'LineWidth', 1.5); % 绘制 3D 曲线
    end

    xlabel('时间 (s)', 'FontSize', 12);
    ylabel('样本编号', 'FontSize', 12);
    zlabel('振幅', 'FontSize', 12);
    title('前 5 个模拟样本时程 (3D)', 'FontSize', 14);
    grid on;
    view(3);  % 设置三维视角
    hold off;

end