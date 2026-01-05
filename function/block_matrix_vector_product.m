function y = block_matrix_vector_product(Fv, u, parallel_flag)
    % 计算 y = Ku，利用预处理的子块 FFT
    % 输入:
    %   Fv            - 预处理的 FFT 结果，m x m x (2p-1)
    %   u             - 输入向量，mp x 1
    %   parallel_flag - 0 表示非并行，1 表示并行
    % 输出:
    %   y             - 结果向量，mp x 1

    [m, ~, l] = size(Fv);
    p = (l + 1) / 2;  % 恢复子块维度 p

    if length(u) ~= m * p
        error('输入向量维度必须是 m*p');
    end

    u_blocks = reshape(u, p, m)';  % m x p 矩阵，每行是 u_j
    y_blocks = zeros(m, p);  % m x p 矩阵，每行是 y_i

    if parallel_flag == 1
        % 并行计算
        parfor i = 1:m
            y_i = zeros(1, p);  % 临时存储 y_i
            for j = 1:m
                u_j = u_blocks(j, :)';  % p x 1
                u_pad = [u_j; zeros(p-1, 1)];  % 长度 2p-1
                Fu = fft(u_pad);
                Fv_ij = squeeze(Fv(i,j,:));  % K_{i,j} 的 FFT
                result_pad = ifft(Fv_ij .* Fu, 'symmetric');
                Kij_u = real(result_pad(1:p));
                y_i = y_i + Kij_u';
            end
            y_blocks(i, :) = y_i;
        end
    else
        % 非并行计算
        for i = 1:m
            for j = 1:m
                u_j = u_blocks(j, :)';  % p x 1
                u_pad = [u_j; zeros(p-1, 1)];  % 长度 2p-1
                Fu = fft(u_pad);
                Fv_ij = squeeze(Fv(i,j,:));  % K_{i,j} 的 FFT
                result_pad = ifft(Fv_ij .* Fu, 'symmetric');
                Kij_u = real(result_pad(1:p));
                y_blocks(i, :) = y_blocks(i, :) + Kij_u';
            end
        end
    end

    y = reshape(y_blocks', m * p, 1);
end