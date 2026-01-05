function [H_md,H_ms]= diedai_H(H_mt,H_ms_b,omega_x, n_4, N_4, xk, f_s, alpha_d)
    % calculate_H_k 封装函数
    % 输入:
    %   - H_mt: 理论H_mt矩阵 (n_4 x n_4 x N_4)
    %   - H_ms_b:前一次迭代的H矩阵
    %   - omega_x: omega矩阵 (n_4 x N_4)
    %   - n_4: 维度参数
    %   - N_4: omega矩阵的列数
    %   - xk: 样本矩阵 (n x nt)
    %   - f_s: 采样频率
    %   - alpha_d: 迭代参数
    % 输出:
    %   - H_k: 计算结果矩阵

    % 提取随机过程矩阵信息
    n = size(xk, 1);
    nt = size(xk, 2);

    % 定义Hamming窗
    window_length = nt / 8;
    window = hamming(window_length);

    % 计算频率坐标
    freqs = (0:(nt/2)) * (f_s / nt);
    num_freqs = length(freqs);
    PSD_matrix = zeros(n, n, num_freqs);

    % 计算功率谱密度矩阵
    for i = 1:n
        for j = i:n
            if i == j
                PSD = pwelch(xk(i, :), window, [], nt, f_s);
            else
                PSD = cpsd(xk(i, :), xk(j, :), window, [], nt, f_s);
            end
            PSD_matrix(i, j, :) = PSD;
            PSD_matrix(j, i, :) = conj(PSD);
        end
    end
    PSD_matrix = PSD_matrix./(2*2*pi);

    % 将omega_x转换为频率矩阵
    freq_x = omega_x / (2 * pi);

    % 初始化H_ms矩阵
    H_ms = zeros(n_4, n_4, N_4);

    % 逐列计算H_ms
    for p = 1:N_4
        temp_S_ms = zeros(n_4, n_4);
        for i = 1:n_4
            for j = 1:n_4
                freq_val = freq_x(i, p);
                [~, idx] = min(abs(freqs - freq_val));
                S_f = PSD_matrix(:, :, idx);
                L_f = chol(S_f, 'lower');
                PSD_value = L_f(i, j);
                temp_S_ms(i, j) = PSD_value;
            end
        end
        H_ms(:, :, p) = temp_S_ms;
    end

    % 计算H_k
    % H_md = ((H_mt ./ H_ms) ).^ alpha_d.* H_ms_b;
    H_md = ((H_mt - H_ms) ).* alpha_d + H_ms_b;
    H_md(isnan(H_md)) = 0;
end
