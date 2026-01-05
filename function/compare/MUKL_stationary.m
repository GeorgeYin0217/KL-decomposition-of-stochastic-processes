function X_t_samples = MUKL_stationary(S_m, num_samples, N_eig_1, num, f_s,use_fft_method)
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

if use_fft_method
    % 遍历下三角（包括对角线）
    for i = 1:n_3
        for j = 1:i
            % 计算自相关函数,根据是否为对角线元素调整num
            current_num = num;
            [R_t_v, ~, ~, ~] = compute_psd(S_m(i, j), current_num, f_s, false);
            R{i, j} = real(R_t_v);
            % 利用对称性填充上三角
            if i ~= j
                R{j, i} = R{i,j};
            end
        end
    end
    % 预处理子块
    Fv = preprocess_toeplitz_blocks(R) .* dt; % 注意乘以积分权重dt
    % 创建函数句柄
    parallel_flag = 0; % 并行计算标识
    Afun = @(x) block_matrix_vector_product(Fv, x, parallel_flag);
    % 使用eigs，传入函数句柄
    [V_0, D_1] = eigs(Afun, num * n_3, N_eig_1);
else
    % 确定子块的大小（假设所有 R{i,j} 的大小一致）
    sub_block_size = num;
    % 初始化 K 矩阵
    K = zeros(n_3 * sub_block_size);
    % 循环遍历 R，构建 K
    for i = 1:n_3
        for j = 1:i
             % 计算自相关函数,根据是否为对角线元素调整num
            current_num = num;
            [R_t_v, ~, ~, ~] = compute_psd(S_m(i, j), current_num, f_s, false);
            % 计算 K 中子块的起始行和列
            start_row = (i - 1) * sub_block_size + 1;
            start_col = (j - 1) * sub_block_size + 1;
            % 将 Toeplitz 子块放入 K
            K_ij = toeplitz(real(R_t_v));
            K(start_row:start_row + sub_block_size - 1, start_col:start_col + sub_block_size - 1) = K_ij;
            if i ~= j
                K(start_col:start_col + sub_block_size - 1,start_row:start_row + sub_block_size - 1) = K_ij;
            end
        end
    end
    [V_0, D_1] = eigs(K .* dt, N_eig_1);
end
V_1 = diag(1/sqrt(dt))*V_0;% 乘以形函数矩阵,分段常数元法基函数是正交归一的,且系数矩阵是酉矩阵,所以得到的特征向量是正交归一的,无需归一化处理



% 提取特征值并去除负特征值
eigs_1 = diag(D_1); % 提取特征值矩阵 D 的对角线元素
positive_idx = find(eigs_1 > 0);
N_eigs =  length(positive_idx);
eigs_p = eigs_1(positive_idx(1:N_eigs));        
V_p = V_1(:, positive_idx(1:N_eigs));  
[eigs1, idx] = sort(eigs_p, 'descend');  % 从大到小排序
V1 = V_p(:, idx);            % 相应地重新排列特征向量

s_kl = length(eigs1); % 实际的展开数量
lambda_1 = diag(sqrt(eigs1)); % 特征值矩阵
% 初始化结果矩阵
X_t_samples = zeros(n_3,num_samples, num); 
% 普通随机变量
xi = randn(num_samples,s_kl);
rows_per_process = floor(size(V1, 1) / n_3);  % 每个过程的行数
start_rows = 1 + (0:(n_3-1)) * rows_per_process;
end_rows = start_rows + rows_per_process - 1;
end_rows(end) = min(end_rows(end), size(V1, 1)); % 确保最后一个过程的行数不超过 V1 的行数
% 生成 X_1 样本并存储 
% 循环模拟每个样本
for i = 1:num_samples
    xi_1 = xi(i,:); % 提取标准高斯随机变量向量
    % 循环模拟每个随机过程
    for j = 1:n_3
        % 提取 V1 的对应行
        V1_j = V1(start_rows(j):end_rows(j), :);
        % 计算 X_t
        X_1 = xi_1 * lambda_1 * V1_j'; 
        % 存储结果
        X_t_samples(j, i, :) = X_1;
    end
end
end


