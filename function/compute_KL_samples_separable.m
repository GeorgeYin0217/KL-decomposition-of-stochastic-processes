function X_t_samples = compute_KL_samples_separable(num_samples, N_eigs_s, N_eigs_t, W_sem, t, dt, theta, v, unique_coords)
    % 计算可分离随机场的KL展开样本
    % 输入:
    %   num_samples   - 样本数
    %   N_eigs_s      - 空间特征值展开数
    %   N_eigs_t      - 时间特征值展开数
    %   W_sem         - 空间权重矩阵 (对角矩阵, n × n)
    %   t             - 时间网格 (1 × nt)
    %   dt            - 时间步长 (标量或向量, nt × 1)
    %   theta         - 参数 theta (向量)
    %   v             - 位移向量 (每个点的位移, n × 2)
    %   unique_coords - 唯一坐标 (n × 2)
    %   xi            - 随机向量 (num_samples × (N_eigs_s * N_eigs_t))
    % 输出:
    %   X_t_samples   - KL分解生成的时空样本矩阵 (num_samples × (n * nt))

    % 获取网格尺寸
    t= t';
    n = size(unique_coords, 1); % 空间点数
    nt = length(t); % 时间点数

    % 计算空间和时间协方差矩阵
    [~, temporal_term, spatial_term] = AMHW_Lagrange_Correlation(unique_coords, t, theta, v);

    % --- 空间KL展开 ---
    % 计算空间协方差矩阵 K_s = spatial_term * W_sem
    K_s = spatial_term * W_sem;

    % 计算特征值和特征向量
    tic;
    [V_s, D_s, flag_s] = eigs(K_s, N_eigs_s);
    elapsedTime_s = toc;
    if flag_s ~= 0
        warning('空间特征值计算未完全收敛，flag = %d', flag_s);
    end
    fprintf('空间特征值计算耗时: %.2f 秒\n', elapsedTime_s);

    % 正交归一化 (使用 W_sem)
    try
        G_s = real(V_s' * W_sem * V_s);
        L_s = chol(G_s, 'lower');
        V_s1 = real(V_s * (inv(L_s))');
    catch
        G_s = real(V_s' * W_sem * V_s);
        epsilon = 1e-10;
        G_s_reg = G_s + epsilon * eye(size(G_s));
        L_s = chol(G_s_reg, 'lower');
        V_s1 = real(V_s * (inv(L_s))');
    end

    % 提取并排序正特征值
    eigs_s = real(diag(D_s));
    positive_idx_s = find(eigs_s > 0);
    N_eigs_s = min(length(positive_idx_s), N_eigs_s);
    eigs_s_p = eigs_s(positive_idx_s(1:N_eigs_s));
    V_s_p = V_s1(:, positive_idx_s(1:N_eigs_s));
    [eigs_s, idx_s] = sort(eigs_s_p, 'descend');
    V_s1 = V_s_p(:, idx_s);

    % 验证空间特征向量的正交归一性质
    V_s_ortho_s = V_s1' * W_sem * V_s1;
    identity_matrix = eye(size(V_s_ortho_s));
    error_matrix_s = V_s_ortho_s - identity_matrix;
    if max(abs(error_matrix_s(:))) < 1e-5
        disp(['空间 V_s_ortho 接近单位矩阵，最大误差为 ', num2str(max(abs(error_matrix_s(:)))), '，验证通过']);
    else
        disp(['空间 V_s_ortho 不是单位矩阵，最大误差为 ', num2str(max(abs(error_matrix_s(:)))), '，验证失败']);
    end

    % --- 时间KL展开 ---
    % 计算时间协方差矩阵 K_t = temporal_term * diag(dt)
    Dt = diag(dt);
    K_t = temporal_term * dt;

    % 计算特征值和特征向量
    tic;
    [V_t, D_t, flag_t] = eigs(K_t, N_eigs_t);
    elapsedTime_t = toc;
    if flag_t ~= 0
        warning('时间特征值计算未完全收敛，flag = %d', flag_t);
    end
    fprintf('时间特征值计算耗时: %.2f 秒\n', elapsedTime_t);

    % 正交归一化 (使用 diag(dt))
    try
        G_t = real(V_t' * Dt * V_t);
        L_t = chol(G_t, 'lower');
        V_t1 = real(V_t * (inv(L_t))');
    catch
        G_t = real(V_t' * Dt * V_t);
        epsilon = 1e-10;
        G_t_reg = G_t + epsilon * eye(size(G_t));
        L_t = chol(G_t_reg, 'lower');
        V_t1 = real(V_t * (inv(L_t))');
    end

    % 提取并排序正特征值
    eigs_t = real(diag(D_t));
    positive_idx_t = find(eigs_t > 0);
    N_eigs_t = min(length(positive_idx_t), N_eigs_t);
    eigs_t_p = eigs_t(positive_idx_t(1:N_eigs_t));
    V_t_p = V_t1(:, positive_idx_t(1:N_eigs_t));
    [eigs_t, idx_t] = sort(eigs_t_p, 'descend');
    V_t1 = V_t_p(:, idx_t);

    % 验证时间特征向量的正交归一性质
    V_t_ortho_t = V_t1' * Dt * V_t1;
    identity_matrix_t = eye(size(V_t_ortho_t));
    error_matrix_t = V_t_ortho_t - identity_matrix_t;
    if max(abs(error_matrix_t(:))) < 1e-5
        disp(['时间 V_t_ortho 接近单位矩阵，最大误差为 ', num2str(max(abs(error_matrix_t(:)))), '，验证通过']);
    else
        disp(['时间 V_t_ortho 不是单位矩阵，最大误差为 ', num2str(max(abs(error_matrix_t(:)))), '，验证失败']);
    end

% --- 组合时空场 ---
% 初始化结果数组 (num_samples × nt × n)
X_t_samples = zeros(num_samples, nt, n);

% 计算特征值权重
lambda_s = sqrt(eigs_s); % 空间特征值开方
lambda_t = sqrt(eigs_t); % 时间特征值开方
% 生成随机变量 xi（只生成一次）
xi = randn(num_samples, N_eigs_s,N_eigs_t);
% 为每个样本生成时空场
for i = 1:num_samples
    % 提取随机系数
    xi_i = reshape(xi(i, 1:(N_eigs_s * N_eigs_t)), N_eigs_s, N_eigs_t);
    
    % 初始化时空场
    X_i = zeros(nt, n); % 形状为 (nt × n)，时间点 × 空间点
    
    % 组合空间和时间KL展开
    for s = 1:N_eigs_s
        for t_idx = 1:N_eigs_t
            % 权重
            weight = lambda_s(s) * lambda_t(t_idx) * xi_i(s, t_idx);
            % 空间特征向量 (n × 1)
            psi_s = V_s1(:, s);
            % 时间特征向量 (nt × 1)
            theta_t = V_t1(:, t_idx);
            % 外积并转置为 (nt × n)
            X_i = X_i + weight * (theta_t * psi_s');
        end
    end
    
    % 存储到结果数组
    X_t_samples(i, :, :) = X_i; % 形状为 (1 × nt × n)
end
end