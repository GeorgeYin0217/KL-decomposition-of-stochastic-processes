function R_ij_ave = plot_crossR_t(X_t_samples, f_s, i, j)
    % 输入:
    %   X_t_samples - 随机过程样本数据，尺寸为 (n_processes x num_samples x n_time_points)
    %   f_s         - 采样频率 (Hz)
    %   i           - 需要计算互相关函数的第 i 个过程
    %   j           - 需要计算互相关函数的第 j 个过程
    % 输出:
    %   R_ij_ave    - 第 i 和第 j 个过程的互相关函数的集合平均 (n_time_points x 1)

    % ----------------------- 1) 提取第 i 和第 j 个过程的样本 -----------------------
    X_i = squeeze(X_t_samples(i, :, :));  % (num_samples x n_time_points)
    X_j = squeeze(X_t_samples(j, :, :));  % (num_samples x n_time_points)

    num_samples = size(X_t_samples, 2);  % 样本数量
    n_time_points = size(X_t_samples, 3);  % 时间点数量

    % ----------------------- 2) 计算互相关函数 R_ij -----------------------
    R_ij = (X_i' * X_j) / num_samples;  % 计算互相关函数 (n_time_points x n_time_points)

    % ----------------------- 3) 对 R_ij 做「集合平均」 -----------------------
    n_ave = size(R_ij, 1);  % n_time_points
    tmp_R_ij_ave = zeros(1, n_ave);  % 初始化集合平均结果

    for k = 0 : n_ave - 1
        % 提取对角线元素
        diag_elements_1 = diag(R_ij, k);  % R_ij 主对角线右上第 k 条
        diag_elements_2 = diag(R_ij, -k);  % R_ij 主对角线左下第 k 条
        % 计算对角线元素的和
        sum_diag = sum(diag_elements_1) + sum(diag_elements_2);
        % 计算平均值并存储
        tmp_R_ij_ave(k+1) = sum_diag / (2 * (n_ave - k));
    end

    % 存储集合平均结果
    R_ij_ave = tmp_R_ij_ave;

    % ================= 4) 绘制互相关函数集合平均图 =================
    time_points = 1:n_time_points;
    time = time_points / f_s;  % 时间向量 (秒)
    
    % 绘制第 i 和第 j 个过程的互相关函数集合平均图
    figure('Name', sprintf('Cross-Correlation between Process %d and Process %d', i, j), 'NumberTitle', 'off');
    plot(time, R_ij_ave, 'k-', 'LineWidth', 1.2);
    xlabel('Time (s)');
    ylabel('Cross-Correlation Ensemble Average');
    title(sprintf('Ensemble Average of Cross-Correlation between Process %d and Process %d', i, j));
    grid on;
end
