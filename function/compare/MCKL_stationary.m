function X_t_samples = MCKL_stationary(S_m, num_samples, N_eig_1, num, f_s,use_fft_method)
% 使用谱表示方法模拟多元随机过程。
%
% Args:
%     S_m: 互谱密度矩阵。
%     num_samples: 要生成的样本数。
%     N_eig_1: 特征值截断数。
%     num: 时间点数。
%     f_s: 采样频率。
%
% Returns:
%     X_t_samples: 模拟时间序列的 3D 数组。
%               维度：（过程数）x（样本数）x（时间点数）
t_max = num / f_s;                       % 时间最大值
t = linspace(0, t_max, num+1);
dt = abs(t(1)-t(2));                     % 时间步长
n_3 = length(S_m);
% 初始化 R
R = cell(n_3, n_3);
% % 确定子块的大小（假设所有 R{i,j} 的大小一致）
sub_block_size = num;
% 初始化 K 矩阵
K = zeros(n_3 * sub_block_size);
% 遍历下三角（包括对角线）
for i = 1:n_3
    for j = 1:i
        % 计算自相关函数,根据是否为对角线元素调整num
        current_num = num;
        [R_t_v, ~, ~, ~] = compute_psd(S_m(i, j), current_num, f_s, false);
        R{i, j} = real(R_t_v);
        start_row = (i - 1) * sub_block_size + 1;
        start_col = (j - 1) * sub_block_size + 1;
        % 将 Toeplitz 子块放入 K
        K(start_row:start_row + sub_block_size - 1, start_col:start_col + sub_block_size - 1) = toeplitz(R{i, j});
        % 利用对称性填充上三角
        if i ~= j
            R{j, i} = R{i,j};
            K(start_col:start_col + sub_block_size - 1,start_row:start_row + sub_block_size - 1) = toeplitz(R{i,j});
        end
    end
end

% 初始化 cell 数组
eigs_cell = cell(1, n_3);
V_cell = cell(1, n_3);
for i = 1:n_3
    if use_fft_method
        % 方法1：FFT 加速
        R_t_v = R{i, i};  % 获取 R 的对角线元素
        Afun = @(x) fft_matrix_vector_product(R_t_v .* dt, x); % 注意乘以积分权重 dt
        [V_0, D_1] = eigs(Afun, num, N_eig_1);
    else 
        R_m = toeplitz(R{i, i}); % 获取 K 的对角线子矩阵
        [V_0, D_1] = eigs(R_m .* dt, N_eig_1);
    end
    V_1 = diag(1 / sqrt(dt)) * V_0; % 乘以形函数矩阵
    % 提取特征值并去除负特征值
    eigs_1 = diag(D_1);
    positive_idx = find(eigs_1 > 0);
    N_eigs(i) = length(positive_idx);
    eigs_p = eigs_1(positive_idx(1:N_eigs(i)));
    V_p = V_1(:, positive_idx(1:N_eigs(i)));
    [eigs1, idx] = sort(eigs_p, 'descend');
    V1 = V_p(:, idx);
    % 存储特征值和特征向量
    eigs_cell{i} = eigs1;
    V_cell{i} = V1;
end

% 获取子块的大小
sub_block_size = size(V_cell{1}, 1);
% 初始化 C 矩阵
C = zeros(sum(N_eigs));
% 循环计算 C 的下三角子块
for i = 1:n_3
    for j = 1:i  % 只计算下三角部分
        % 检查是否是对角线块
        if i == j
            % 对角线块设置为单位矩阵
            start_row_C = (i - 1) * N_eigs(i) + 1;
            end_row_C = i * N_eigs(i);
            C(start_row_C:end_row_C, start_row_C:end_row_C) = diag(eigs_cell{i});
        else
            % 非对角线块，计算积分
            % 获取特征值和特征向量 
            phi_i = V_cell{i};
            phi_j = V_cell{j};
            % 计算 C_km^ij 子块 (使用矩阵乘法)
            start_row = (i - 1) * sub_block_size + 1;
            end_row = i * sub_block_size;
            start_col = (j - 1) * sub_block_size + 1;
            end_col = j * sub_block_size;
            K_subblock = K(start_row:end_row, start_col:end_col);
            C_subblock = dt*dt*(phi_i' * K_subblock * phi_j) ;
            % 将 C_km^ij 子块放入 C 矩阵的下三角部分
            start_row_C = (i - 1) * N_eigs(i) + 1;
            end_row_C = i * N_eigs(i);
            start_col_C = (j - 1) * N_eigs(j) + 1;
            end_col_C = j * N_eigs(j);
            C(start_row_C:end_row_C, start_col_C:end_col_C) = C_subblock;         
        end
    end
end
% 用下三角部分填充上三角部分
C = C + triu(C',1);
try
    % 尝试直接进行 Cholesky 分解
    R_c = chol(C, 'lower');
catch ME
    % 如果直接分解失败，输出错误信息并尝试特征值分解投影法
    % 特征值分解
    [V_e, D_e] = eig(C);
    d = diag(D_e); % 提取特征值
    d(d <= 0) = eps; % 将非正特征值替换为小的正数
    D_pos = diag(d); % 构造新的对角矩阵
    % 重构正定矩阵
    C = V_e * D_pos * V_e';
    % 再次尝试 Cholesky 分解
    try
        R_c = chol(C, 'lower');
    catch ME3
        % 如果投影后仍失败（极罕见），抛出错误
        error(['投影后 Cholesky 分解仍失败: ' ME3.message]);
    end
end

% ==================================KL分解=======================================
s_kl = length(eigs1); % 实际的展开数量
% 初始化结果矩阵
X_t_samples = zeros(n_3,num_samples, num); 
% 普通随机变量
xi = randn(num_samples,n_3*s_kl);
% lambda_2 = sqrt(vertcat(eigs_cell{:}));% 特征值向量
% 生成 X_1 样本并存储 
% 循环模拟每个样本
for i = 1:num_samples
    % 循环模拟每个随机过程
    xi_1 = squeeze(xi(i,:))'; % 提取标准高斯随机变量向量
    xi_2 = R_c*xi_1;
    for j = 1:n_3
        % 提取 V1 的对应行
        V1_j = V_cell{j};
        xi_3 = (xi_2((j-1)*s_kl+1:j*s_kl))';
        % 计算 X_t
        X_1 = xi_3* V1_j';
        % 存储结果
        X_t_samples(j, i, :) = X_1;
    end
end

end


