function X_t_samples = SHF2_1V_nonstationary(num, f_s, num_samples, num_x)
% 参数设置和预定义
f_s_1 = 0.5 * f_s;  % 保持与WAFO方法一致
f_k = linspace(-f_s_1, f_s_1, num);
omega_k = 2 * pi * f_k;
freq_x = linspace(-f_s_1, f_s_1, num_x + 1);
dfreq_x = abs(freq_x(1) - freq_x(2));
t_max = num / f_s;
t = linspace(0, t_max, num);
% 获取功率谱密度和调制函数
[S_omega, a_non, ~] = getPSD_1D(2);
% 预先计算幅值函数和调制函数
A_i_func = matlabFunction(sqrt(2 * 2 * pi * dfreq_x * S_omega));
syms t_a;
a_non_t = double(subs(a_non, t_a, t));
% 生成样本（向量化）
X_t_samples = zeros(num_samples, length(t));
for j = 1:num_samples
    phi_i = 2 * pi * rand(1, num_x);
    freq_min = 2 * pi * freq_x(1:end-1);
    freq_max = 2 * pi * freq_x(2:end);
    omega_i = freq_min + (freq_max - freq_min) .* rand(1, num_x);
    A_i = A_i_func(omega_i);
    X_t_current = sum(A_i.' .* cos(omega_i.' * t + phi_i.'), 1);
    X_t_samples(j, :) = X_t_current;
end
% 应用非平稳调制
X_t_samples = a_non_t .* X_t_samples;
end