function result_fft = fft_matrix_vector_product(R, u)
% FFT加速的循环矩阵向量乘法
% 输入参数:
%   R     - 生成toeplitz矩阵的列向量 (N x 1)
%   u     - 输入迭代向量 (N x 1)
% 输出参数:
%   result_fft - 矩阵向量乘积结果 (N x 1)

    % 强制转换为列向量
    a = R(:);
    u = u(:);
    
    % 验证输入维度
    if length(a) ~= length(u)
        error('输入向量维度必须一致');
    end
    
    l = length(a);
    
    % 构造扩展向量(循环矩阵第一列)
     v = [a; a(end:-1:2)];  % 注意索引避免重复元素
    
    % 补零操作(线性卷积转循环卷积)
    u_pad = [u; zeros(l-1, 1)];
    
    % FFT加速计算
    Fv = fft(v);
    Fu = fft(u_pad);
    result_pad = ifft(Fv .* Fu, 'symmetric');
    
    % 提取有效结果
    result_fft = real(result_pad(1:l));
end