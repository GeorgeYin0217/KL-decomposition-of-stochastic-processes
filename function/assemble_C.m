function C = assemble_C(Cov, eigen_data, W, pos_eigs)
% ASSEMBLEC 根据协方差块(仅存下三角)、特征数据和按列权重矩阵 W 组装大矩阵 C
%
% 输入：
%   Cov         : M×M cell，仅下三角(i>=j)存储未加权的 n×n 协方差块，其余为 []
%   eigen_data  : M×2 cell，
%                 {i,1} 为第 i 块正特征值向量 (长度 pos_eigs(i))
%                 {i,2} 为第 i 块对应的正交归一特征向量矩阵 (n×pos_eigs(i))
%   W           : n×M 加权矩阵；每列对应第 i 块的 n 个空间权重
%   pos_eigs    : M×1 向量，每个元素是第 i 块实际保留的特征值/向量数
%
% 输出：
%   C : 总维度 (sum(pos_eigs)) × (sum(pos_eigs)) 的矩阵
%
% 说明：
%   非对角块采用列权重按行/列缩放（不显式构造对角矩阵）：
%       Rscaled = (R_ij .* W(:,i)) .* (W(:,j))'
%       C_ij    = V_i' * Rscaled * V_j
%   仅访问 Cov 的下三角(i>=j)，并用得到的 C_ij 同时填充上下三角。

    M = numel(pos_eigs);
    block_sizes = pos_eigs(:);
    offsets = [0; cumsum(block_sizes(1:end-1))];
    C_size = sum(block_sizes);
    C = zeros(C_size, C_size);

    % 维度检查
    n_ref = size(Cov{1,1}, 1);
    if size(W,1) ~= n_ref || size(W,2) ~= M
        error('Size mismatch: W must be n×M with n = size(Cov{i,i},1).');
    end

    % 对角块：直接放入特征值
    for i = 1:M
        valsi = eigen_data{i,1};         % p_i×1
        rowsi = offsets(i)+1 : offsets(i)+block_sizes(i);
        C(rowsi, rowsi) = diag(valsi);
    end

    % 非对角块：仅用下三角 Cov{i,j} (i>j)，并对称填充
    for i = 2:M
        Vi   = eigen_data{i,2};          % n×p_i
        wi   = W(:,i);                    % n×1
        rowsi = offsets(i)+1 : offsets(i)+block_sizes(i);

        for j = 1:i-1
            Vj    = eigen_data{j,2};     % n×p_j
            wj    = W(:,j);               % n×1
            colsj = offsets(j)+1 : offsets(j)+block_sizes(j);

            R_ij = Cov{i,j};             % 仅下三角存储
            if isempty(R_ij), continue; end

            % 高效加权：diag(wi)*R_ij*diag(wj)
            Rscaled = (R_ij .* wi) .* (wj.');   % n×n
            C_ij    = Vi' * Rscaled * Vj;

            % 填充上下三角
            C(rowsi, colsj) = C_ij;
            C(colsj, rowsi) = C_ij.';           % 对称
        end
    end
end
