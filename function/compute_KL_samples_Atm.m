function X_t_samples = compute_KL_samples_Atm(num_samples, N_eigs1, W_sem, t,dt, theta, v, unique_coords, xi)
    % 输入:
    %   num_samples   - 样本数
    %   N_eigs1       - 特征值展开数
    %   W_sem         - SEM权重矩阵 (对角矩阵)
    %   t             - 参数 t
    %   theta         - 参数 theta (向量)
    %   v             - 位移向量 (每个点的位移, n × 2)
    %   unique_coords - 唯一坐标 (n × 2)
    %   xi            - 随机向量 (num_samples × s_kl)
    % 输出:
    %   X_t_samples   - KL分解生成的样本矩阵 (num_samples × n)

    % 计算相关矩阵
    [R,temporal_term,spatial_term] = AMHW_Lagrange_Correlation(unique_coords, t, theta, v);

    % 计算矩阵 K
    K = R * W_sem;

    % 计算特征值和特征向量
    tic;
    [V_0, D_1, flag] = eigs(K, N_eigs1);
    elapsedTime = toc;

    % 正交归一化
    try
        G = real(V_0' * W_sem * V_0);
        L = chol(G, "lower");
        V_1 = real(V_0 * (inv(L))');
    catch
        G = real(V_0' * W_sem * V_0);
        epsilon = 1e-10;
        G_reg = G + epsilon * eye(size(G));
        L = chol(G_reg, "lower");
        V_1 = real(V_0 * (inv(L))');
    end

    % 提取并排序正特征值
    eigs_1 = real(diag(D_1));
    positive_idx = find(eigs_1 > 0);
    N_eigs = length(positive_idx);
    eigs_p = eigs_1(positive_idx(1:N_eigs));
    V_p = V_1(:, positive_idx(1:N_eigs));
    [eigs1, idx] = sort(eigs_p, 'descend');
    V1 = V_p(:, idx);

    % 验证特征向量的正交归一性质
    Vetro = V1' * W_sem * V1;
    identity_matrix = eye(size(Vetro));
    error_matrix = Vetro - identity_matrix;
    if max(abs(error_matrix(:))) < 1e-5
        disp(['Vetro 接近单位矩阵，最大误差为 ', num2str(max(abs(error_matrix(:)))), '，验证通过']);
    else
        disp(['Vetro 不是单位矩阵，最大误差为 ', num2str(max(abs(error_matrix(:)))), '，验证失败']);
    end

    % KL分解
    s_kl = N_eigs; % 实际展开数量
    lambda_1 = diag(sqrt(eigs1)); % 特征值矩阵

    % 初始化结果矩阵
    X_t_samples = zeros(num_samples, length(V1));

    % 生成 X_1 样本并存储
    for i = 1:num_samples
        xi_1 = xi(i, 1:s_kl); % 提取标准高斯随机变量向量
        X_1 = xi_1 * lambda_1 * V1'; % 计算 X_1
        X_t_samples(i, :) = X_1; % 存储到结果矩阵
    end
end