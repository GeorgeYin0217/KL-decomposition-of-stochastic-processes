function X_t_samples = compute_MUKL_PC_samples_non_separable(num_samples, N_eigs, w, t,  theta, v, centroids)
    % 计算可分离随机场的KL展开样本
    % 输入:
    %   num_samples   - 样本数
    %   N_eigs_s      - 空间特征值展开数
    %   N_eigs_t      - 时间特征值展开数
    %   Di         -   空间权重向量 (1×n)
    %   t             - 时间网格 (1 × nt)
    %   dt            - 时间步长 (标量或向量, nt × 1)
    %   theta         - 参数 theta (向量)
    %   v             - 位移向量 (每个点的位移, n × 2)
    %   centroids - 唯一坐标 (n × 2)
    %   xi            - 随机向量 (num_samples × (N_eigs_s * N_eigs_t))
    % 输出:
    %   X_t_samples   - KL分解生成的时空样本矩阵 (num_samples × (n * nt))
    
    % 获取网格尺寸
    % t= t';
    % n = size(centroids, 1); % 空间点数
    % nt = length(t); % 时间点数
    % Wi = Di(1)*abs(t(1)-t(2)); % 矩形均匀划分，面积都一样
    % 计算空间和时间协方差矩阵
    [R, ~, ~] = AMHW_Lagrange_Correlation(centroids, t', theta, v);
    Wi = diag(w);
    K = R*Wi;
    % % ================ 直接方法 ==========================%
    [V_0, D_1]= eigs(K,N_eigs);

    V_1 = diag(sqrt(1./w))*V_0;
    % 提取特征值并去除负特征值
    eigs_1 = diag(D_1); % 提取特征值矩阵 D 的对角线元素
    positive_idx = find(eigs_1 > 0);
    N_eigs =  length(positive_idx);
    eigs_p = eigs_1(positive_idx(1:N_eigs));
    V_p = V_1(:, positive_idx(1:N_eigs));
    [eigs1, idx] = sort(eigs_p, 'descend');  % 从大到小排序
    V1 = V_p(:, idx);            % 相应地重新排列特征向量

    % % 验证特征向量的正交归一性质, 特征向量的正交归一性的积分意义上的, 需要乘以权重矩阵
    Vetro = V1'*diag(sqrt(w))*V1;
    % 生成与 Vetro 相同大小的单位矩阵
    identity_matrix = eye(size(Vetro));
    % 计算误差矩阵
    error_matrix = Vetro - identity_matrix;
    if max(abs(error_matrix(:))) < 1e-5
        disp(['Vetro 接近单位矩阵，最大误差为 ', num2str(max(abs(error_matrix(:)))), '，验证通过']);
    else
        disp(['Vetro 不是单位矩阵，最大误差为 ', num2str(max(abs(error_matrix(:)))), '，验证失败']);
    end
    % ==================================KL分解=======================================

    s_kl = length(eigs1); % 实际的展开数量
    lambda_1 = diag(sqrt(eigs1)); % 特征值矩阵
    % 初始化结果矩阵
    X_t_samples = zeros(num_samples, length(V1));

    % % % 拉丁超立方采样
    % mu = zeros(1,s_kl);
    % sigma1 = eye(s_kl);
    % xi = lhsnorm(mu,sigma1,num_samples);% 正态分布的拉丁超立方采样
    % probabilities = voronoi_probabilities_norm(xi,sigma); % 获取每个样本的赋得概率

    % % sobol序列
    % xi = generate_sobol_gaussian(s_kl, num_samples);
    % probabilities = voronoi_probabilities_norm(xi,sigma); % 获取每个样本的赋得概率

    % 高斯随机变量
    xi = randn(num_samples, s_kl);
    % probabilities = voronoi_probabilities_norm(xi,sigma); % 获取每个样本的赋得概率

    % 生成 X_1 样本并存储
    for i = 1:num_samples
        xi_1 = xi(i,:); % 提取标准高斯随机变量向量
        X_1 = xi_1 * lambda_1 * V1';       % 计算 X_1（1 × s_kl）
        X_t_samples(i, :) = X_1;         % 存储到结果矩阵的第 i 行
    end

end