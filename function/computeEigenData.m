function [eigen_data, pos_counts] = computeEigenData(Cov, N_eigs, W)
% COMPUTEEIGENDATA 对协方差 cell 数组的对角块进行特征值分解（按列加权）
%
% 输入：
%   Cov       : M×M cell 数组，上三角存储的 n×n 协方差矩阵（未加权）
%   N_eigs    : 标量，指定每个对角块要求计算的特征值/向量个数
%   W         : n×m 加权矩阵；每一列对应一个时间点上的 n 个空间权重
%
% 输出：
%   eigen_data : M×2 cell 数组
%                {i,1} 排序后的正特征值向量
%                {i,2} 对应的正交归一化特征向量矩阵
%   pos_counts : M×1 向量，每个元素是对应第 i 个变量实际保留的正特征值数量

    M = size(Cov, 1);
    eigen_data = cell(M, 2);
    pos_counts = zeros(M, 1);

    % 维度检查（可选）
    n_ref = size(Cov{1,1}, 1);
    if size(W,1) ~= n_ref
        error('Size mismatch: size(W,1) must equal size(Cov{i,i},1).');
    end
    m = size(W,2); %#ok<NASGU> % 仅说明 W 按列存放时间点权重

    for i = 1:M
        % 取出未加权的协方差矩阵
        K_unweighted = Cov{i,i};

        % 当前列权重对角矩阵
        % Wi = spdiags(sqrt(W(:,i)), 0, n_ref, n_ref); 
        Wi = diag(sqrt(W(:,i)));

        % 加权
        K_i =  Wi * K_unweighted * Wi;
        % 对称化避免数值误差
        K_i = (K_i+K_i')/2;
        % 1) 计算前 N_eigs 个特征值/特征向量
        [V, D] = eigs(K_i, N_eigs);
        
        V1 = Wi\V;

        % 3) 提取正特征值
        eigs_all = real(diag(D));
        pos_idx  = find(eigs_all > 0);
        pos_counts(i) = numel(pos_idx);

        eigs_pos = eigs_all(pos_idx);
        V_pos    = V1(:, pos_idx);

        % 4) 从大到小排序
        [eigs_sorted, sort_idx] = sort(eigs_pos, 'descend');
        V_sorted = V_pos(:, sort_idx);

        % 5) 存入输出
        eigen_data{i,1} = eigs_sorted;
        eigen_data{i,2} = V_sorted;
    end
end
