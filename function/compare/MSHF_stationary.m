function X_t_samples = MSHF_stationary(S_m, num_samples, num_x, num, f_s)
% 使用谱表示方法模拟多元随机过程。
%
% Args:
%     S_m: 互谱密度矩阵。
%     num_samples: 要生成的样本数。
%     num_x: 展开式中的谐波项数。
%     num: 时间点数。
%     f_s: 采样频率。
%
% Returns:
%     X_t_samples: 模拟时间序列的 3D 数组。
%               维度：（过程数）x（样本数）x（时间点数）

f_s_1 = 0.5*f_s;                    % 计算频率(等于0.5*f_s)
t_max = num/f_s;                % 模拟时长 (单位：秒)


freq_x = linspace(0,f_s_1,num_x+1); % 谐和函数分段
dfreq_x = abs(freq_x(1)-freq_x(2));


t = linspace(0, t_max, num);    % 时间向量

%% 生成本次样本的 omega_x & phi_i
H_m = chol(S_m,'lower', 'nocheck');% Cholesky分解
H_mj =  arrayfun(@(elem) matlabFunction(elem, 'Vars', 'omega'), H_m, 'UniformOutput', false);

n_4 = length(H_mj);         % 多元随机过程数
N_4 = num_x;                % 谐和函数叠加数
H_mt = zeros(n_4, n_4, N_4);
X_t_samples = zeros(n_4, num_samples, length(t)); % 初始化
% 外层循环: 生成num_samples个样本
for sampleIdx = 1 : num_samples
    % 初始化单次样本
    xk = zeros(n_4, length(t));
    % 随机频率
    % 每个区间上服从均匀分
    omega_x = zeros(n_4, N_4);
    for i = 1 : N_4
        freq_min = 2*pi*freq_x(i);
        freq_max = 2*pi*freq_x(i+1);
        omega_x(:,i) =freq_min+(freq_max-freq_min)*rand(n_4,1);
    end
    % % 获取随机相位
    phi_i = 2 * pi * (rand(n_4, N_4) * (1 - eps) + eps);
    % 获取理论H_value
    for p = 1:N_4  % 处理每一列omega_x
        temp_matrix = zeros(n_4, n_4);  % 临时矩阵存储当前p对应的n_4×n_4结果
        for i = 1:n_4
            for j = 1:n_4
                % 将omega_x矩阵第i行、第p列的值代入H_mj{i, j}
                omega_val = omega_x(i, p);
                temp_matrix(i, j) = H_mj{i, j}(omega_val);  % 直接调用H_mj{i, j}
            end
        end
        H_mt(:, :, p) = temp_matrix;  % 将临时矩阵赋值到H_mt的第p层
    end
    xk = zeros(n_4, length(t));
    for j = 1 : n_4
        for m = 1 : n_4
            for l = 1 : N_4
                % 当前频率
                freq = omega_x(m, l);
                % 1) 取出复数值 H_{jm}(\omega_{ml})
                H_value = H_mt(j,m,l) ;
                % 2) 幅值 = |H_{jm}(freq)|
                amplitudeVal = 2*abs(H_value)*sqrt(2*pi*dfreq_x);
                % 3) 相位 = angle(H_{jm}(freq))
                thetaVal = angle(H_value);
                % 4) 与 phi_{ml} 合并
                phase = -thetaVal + phi_i(m, l);
                % 5) 叠加到 Y_j(t)
                xk(j, :) = xk(j, :) + amplitudeVal * cos(freq .* t + phase);
            end
        end
    end
    % ========== 将本次 xk 存入三维数组 ==========
    %  第 sampleIdx 个切片
    X_t_samples(:,sampleIdx,:) = xk;
end
end


