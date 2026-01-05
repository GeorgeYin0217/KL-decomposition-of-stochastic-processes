function C_blocks = assemble_C_cell(Cov, eigen_data, W, pos_eigs)
% ASSEMBLE_C_LOWER_CELL
% 根据协方差块(仅存下三角)、特征数据和按列权重矩阵 W，
% 组装“仅对角与下三角”的块阵表示，返回为 M×M 的 cell 数组。
%
% 输入：
%   Cov         : M×M cell，仅下三角(i>=j)存储未加权的 n×n 协方差块，其余为 []
%   eigen_data  : M×2 cell，
%                 {i,1} 为第 i 块保留的正特征值向量，长度为 pos_eigs(i)
%                 {i,2} 为第 i 块对应的特征向量矩阵，大小 n×pos_eigs(i)，列正交归一
%   W           : n×M 加权矩阵；第 i 列为第 i 块的 n 个空间权重
%   pos_eigs    : M×1 向量，每个元素是第 i 块实际保留的特征值/向量数
%
% 输出：
%   C_blocks    : M×M cell，仅在 i>=j 位置存储块矩阵：
%                 - 对角块(i=i)：diag(eigen_data{i,1})，大小 p_i×p_i
%                 - 下三角块(i>j)：C_ij = V_i' * ( (R_ij .* w_i) .* w_j' ) * V_j，大小 p_i×p_j
%                 - 上三角块(i<j)：[]（不存储，上三角可由转置在使用时重建）
%
% 说明：
%   - 仅访问 Cov 的下三角 (i>=j)，与输入一致；
%   - 非对角块采用列权重按行/列缩放（不显式构造对角矩阵）：
%       Rscaled = (R_ij .* W(:,i)) .* (W(:,j))'
%       C_ij    = V_i' * Rscaled * V_j
%   - 若需要完整对称矩阵，可在外部按需拼装：C_{ji} = C_{ij}'

    % -------- 基本尺寸与检查 --------
    M = numel(pos_eigs);
    if ~isequal(size(Cov), [M, M])
        error('Size mismatch: Cov must be an M×M cell.');
    end
    if ~isequal(size(eigen_data), [M, 2])
        error('Size mismatch: eigen_data must be an M×2 cell.');
    end

    C_blocks = cell(M, M);
    C_blocks(:) = {[]};

    % 参考维度 n、W 的检查
    n_ref = size(Cov{1,1}, 1);
    if size(W,1) ~= n_ref || size(W,2) ~= M
        error('Size mismatch: W must be n×M with n = size(Cov{1,1},1).');
    end

    % 检查对角 Cov{i,i} 的尺寸一致性
    for i = 1:M
        if isempty(Cov{i,i})
            error('Cov{%d,%d} (diagonal) is empty, expected n×n.', i, i);
        end
        if any(size(Cov{i,i}) ~= [n_ref, n_ref])
            error('Size mismatch at Cov{%d,%d}. Expected %d×%d.', i, i, n_ref, n_ref);
        end
    end

    % -------- 填充对角块：特征值对角阵 --------
    for i = 1:M
        p_i   = pos_eigs(i);
        valsi = eigen_data{i,1};      % p_i×1
        Vi    = eigen_data{i,2};      % n×p_i

        if numel(valsi) ~= p_i
            error('Length of eigen_data{%d,1} does not match pos_eigs(%d).', i, i);
        end
        if size(Vi,1) ~= n_ref || size(Vi,2) ~= p_i
            error('Size mismatch at eigen_data{%d,2}. Expected %d×%d.', i, n_ref, p_i);
        end

        C_blocks{i,i} = diag(valsi);  % p_i×p_i
    end

    % -------- 下三角非对角块 --------
    for i = 2:M
        p_i = pos_eigs(i);
        Vi  = eigen_data{i,2};    % n×p_i
        w_i = W(:,i);             % n×1

        for j = 1:i-1
            p_j = pos_eigs(j);
            Vj  = eigen_data{j,2};    % n×p_j
            w_j = W(:,j);             % n×1

            R_ij = Cov{i,j};          % 仅下三角存储
            if isempty(R_ij)
                % 若输入下三角为空则跳过（允许稀疏块）
                continue;
            end
            if any(size(R_ij) ~= [n_ref, n_ref])
                error('Size mismatch at Cov{%d,%d}. Expected %d×%d.', i, j, n_ref, n_ref);
            end

            % 高效加权：diag(w_i)*R_ij*diag(w_j)（不显式构造对角阵）
            Rscaled = (R_ij .* w_i) .* (w_j.');   % n×n

            % 投影到截断子空间：p_i×p_j
            C_ij = Vi' * Rscaled * Vj;

            % 仅存储下三角块
            C_blocks{i,j} = C_ij;     % p_i×p_j
            % 上三角(i<j)不存储：C_blocks{j,i} 仍为 []
        end
    end
end