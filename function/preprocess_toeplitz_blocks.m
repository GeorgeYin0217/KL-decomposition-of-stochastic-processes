function Fv = preprocess_toeplitz_blocks(R)
    % 预处理子块的 FFT
    % 输入:
    %   R - m x m 的 cell 数组，R{i,j} 是 K_{i,j} 的第一行 (p x 1)
    % 输出:
    %   Fv - 存储每个子块循环矩阵第一列的 FFT，维度 m x m x (2p-1)

    m = size(R, 1);  % 子块行数
    p = length(R{1,1});  % 假设所有子块第一行长度一致
    l = 2*p - 1;  % 循环矩阵第一列长度

    Fv = zeros(m, m, l);  % 预分配 FFT 结果

    for i = 1:m
        for j = i:m  % 只处理上三角（包括对角线）
            % 提取 K_{i,j} 的第一行
            a = R{i,j};  % p x 1 列向量
            if size(a, 2) > 1
                a = a';  % 确保是列向量
            end

            %构造循环矩阵第一列
            v = [a; a(end:-1:2)];  % 长度 2p-1

            % 计算 FFT
            Fv(i,j,:) = fft(v);
            if i ~= j
                Fv(j,i,:) = Fv(i,j,:);  % 对称性
            end
        end
    end
end