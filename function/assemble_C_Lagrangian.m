function C = assemble_C_Lagrangian(Cov, eigen_data, W, pos_eigs)
% ASSEMBLEC 根据协方差块、特征数据和按列权重矩阵 W 组装大矩阵 C
%
% 输入：
%   Cov         : M×M cell，可为全矩阵；若只存三角，则需要同时提供上下三角，
%                 本函数不会用转置去填另一半。
%   eigen_data  : M×2 cell
%                 {i,1} 为第 i 块正特征值向量 (长度 pos_eigs(i))
%                 {i,2} 为第 i 块对应的正交归一特征向量矩阵 (n×pos_eigs(i))
%   W           : n×M 加权矩阵；每列对应一个块的 n 个空间权重
%   pos_eigs    : M×1 向量，每个元素是第 i 块实际保留的特征值/向量数
%
% 输出：
%   C : 维度 (sum(pos_eigs)) × (sum(pos_eigs)) 的矩阵
%
% 说明（拉格朗日权重按行/列缩放）：
%   C_ij = V_i' * ( diag(W(:,i)) * R_ij * diag(W(:,j)) ) * V_j
%   为避免构造对角阵，采用逐元素缩放：
%   Rscaled = (R_ij .* W(:,i)) .* (W(:,j))'
%   C_ij    = V_i' * Rscaled * V_j

    % 基本尺寸与分块位移
    M = numel(pos_eigs);
    block_sizes = pos_eigs(:);
    offsets = [0; cumsum(block_sizes(1:end-1))];
    C_size = sum(block_sizes);
    C = zeros(C_size, C_size);

    % 维度检查
    n_ref = size(Cov{1,1}, 1);
    if size(W,1) ~= n_ref || size(W,2) ~= M
        error('Size mismatch: W must be n×M with n = size(Cov{1,1},1).');
    end

    % 逐块计算
    for i = 1:M
        % 第 i 块的特征对
        Vi    = eigen_data{i,2};           % n×p_i
        valsi = eigen_data{i,1};           % p_i×1
        p_i   = block_sizes(i);
        if size(Vi,2) ~= p_i || numel(valsi) ~= p_i
            error('Size mismatch in eigen_data for block %d.', i);
        end
        rowsi = offsets(i)+1 : offsets(i)+p_i;

        % 对角块：直接放入特征值
        C(rowsi, rowsi) = diag(valsi);

        % 非对角块（两侧都独立计算，不做下三角镜像填充）
        wi = W(:,i);                        % n×1
        for j = 1:M
            if j == i, continue; end

            Vj   = eigen_data{j,2};         % n×p_j
            p_j  = block_sizes(j);
            if size(Vj,2) ~= p_j
                error('Size mismatch in eigen_data for block %d.', j);
            end
            colsj = offsets(j)+1 : offsets(j)+p_j;

            % 取 R_ij
            Rij = Cov{i,j};
            if isempty(Rij)
                error('Cov{%d,%d} is empty. Provide R_ij explicitly (no triangular mirroring).', i, j);
            end
            if ~isequal(size(Rij), [n_ref, n_ref])
                error('Size mismatch: Cov{%d,%d} must be %d×%d.', i, j, n_ref, n_ref);
            end

            wj = W(:,j);                    % n×1

            % 高效加权：diag(wi)*Rij*diag(wj)
            Rscaled = (Rij .* wi) .* (wj.');   % n×n

            % C_ij = V_i' * Rscaled * V_j  (维度 p_i × p_j)
            C_ij = Vi' * Rscaled * Vj;

            % 直接放入对应块（不转置、不镜像）
            C(rowsi, colsj) = C_ij;
        end
    end
end
