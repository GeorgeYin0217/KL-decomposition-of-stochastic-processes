function X_t_samples = simulate_MCKL(eigen_data, pos_eigs, X_c, Mu, num_samples)
% SIMULATEKLE_FAST 向量化版 Karhunen–Loève 展开随机场模拟
%
% 输入参数：
%   eigen_data  - M×2 cell 数组，第 j 行：
%                 {j,1}：长度为 p_j 的正特征值向量
%                 {j,2}：n×p_j 的正交归一化特征向量矩阵 V_j
%   pos_eigs    - M×1 向量，第 j 个元素为 p_j（第 j 个变量保留的特征数量）
%   X_c         - （1）稠密矩阵 L，大小 (sum(pos_eigs))×(sum(pos_eigs))
%                 （2）或块下三角 cell 数组 L_cell，大小 M×M，块尺寸 p_i×p_j，仅 i>=j 非空
%   Mu          - M×1 cell 数组，第 j 行为 n×1 的均值向量 μ_j
%   num_samples - 要生成的随机场样本数量
%
% 输出：
%   X_t_samples - 大小为 M×num_samples×n 的三维数组，
%                 第 j 层、第 i 个切片为第 j 个变量的第 i 个样本（行向量形式）

    % 变量个数 M，总特征数量的累计索引 cum_idx
    M = numel(pos_eigs);
    cum_idx = [0; cumsum(pos_eigs(:))];  % 长度 M+1
    % 空间离散点数 n（每个变量的特征向量行数）
    n = size(eigen_data{1,2}, 1);
    % 初始化输出数组
    X_t_samples = zeros(M, num_samples, n);

    % 1) 生成所有样本的标准正态系数 xi
    total_p = sum(pos_eigs);
    % xi = lhsnorm(zeros(1,total_p), eye(total_p), num_samples)';  % total_p×num_samples
    xi = randn(total_p, num_samples); % 普通高斯随机变量 xi

    % 2) 将标准系数投影到协方差空间：xi2_all = X_c * xi
    if iscell(X_c)
        % ---- 使用块下三角 cell 的乘法 ----
        % 先把 xi 切成块 Xi_blk{j}（p_j×num_samples）
        Xi_blk = cell(M,1);
        for j = 1:M
            idx0 = cum_idx(j) + 1; idx1 = cum_idx(j+1);
            Xi_blk{j} = xi(idx0:idx1, :);
        end

        % 逐块相乘并按块拼接
        Yi_blk = cell(M,1);
        % 推断元素类型
        T = 'double';
        for t = 1:M
            if ~isempty(X_c{t,t}), T = class(X_c{t,t}); break; end
        end
        for i = 1:M
            pi = pos_eigs(i);
            % 使用 like 保持数值类型一致
            tmp = zeros(pi, num_samples, T);
            for j = 1:i
                Lij = X_c{i,j};
                if ~isempty(Lij)
                    % Lij 尺寸应为 (p_i × p_j)
                    tmp = tmp + Lij * Xi_blk{j};
                end
            end
            Yi_blk{i} = tmp;
        end
        xi2_all = vertcat(Yi_blk{:});  % (total_p × num_samples)
    else
        % ---- 兼容旧版：稠密矩阵乘法 ----
        xi2_all = X_c * xi;  % total_p×num_samples
    end

    % 3) 针对每个变量 j，一次性计算所有 num_samples 个样本
    for j = 1:M
        % 提取第 j 段系数 xi_j_all（p_j×num_samples）
        idx0 = cum_idx(j) + 1;
        idx1 = cum_idx(j+1);
        Xi_j_all = xi2_all(idx0:idx1, :);

        % 特征向量和均值
        Vj  = eigen_data{j,2};  % n×p_j 特征向量矩阵
        muj = Mu{j};            % n×1 均值向量

        % 向量化生成：Xj_all = Vj * Xi_j_all + muj（n×num_samples）
        Xj_all = Vj * Xi_j_all;      % n×num_samples
        Xj_all = Xj_all + muj;       % 均值广播

        % 将结果存入输出数组（转置为 num_samples×n）
        X_t_samples(j, :, :) = Xj_all.';
    end
end