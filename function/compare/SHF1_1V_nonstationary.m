function X_t_samples = SHF1_1V_nonstationary(num, f_s, num_samples, num_x)
% 参数设置和预定义
f_s_1 = 0.5 * f_s;
f_k = linspace(-f_s_1, f_s_1, num);
omega_k = 2 * pi * f_k;
freq_x = linspace(-f_s_1, f_s_1, num_x + 1);
t_max = num / f_s;
t = linspace(0, t_max, num);
num_samples_cdf = 10000;
% 获取功率谱密度和调制函数
[S_omega, a_non, S_freq] = getPSD_1D(2);
% 将符号函数转换为数值函数
S_omega_k = matlabFunction(S_omega);
S_freq_k = matlabFunction(S_freq);
syms t_a;
a_non_t = double(subs(a_non, t_a, t));
% 计算每个频段的能量 Ei
E_i = zeros(1, num_x);
for i = 1:num_x
    E_i(i) = integral(S_omega_k, 2 * pi * freq_x(i), 2 * pi * freq_x(i+1));
end
A_i = sqrt(2 * E_i);
% 构建概率密度函数 p_omega 和逆CDF函数
p_omega = S_omega ./ E_i;  % element-wise division
p_omega_handles = arrayfun(@(p) matlabFunction(p, 'Vars', sym('omega')), p_omega, 'UniformOutput', false);
inverse_cdf_funcs = cell(1, num_x);
for i = 1:num_x
    omega_min = 2 * pi * freq_x(i);
    omega_max = 2 * pi * freq_x(i+1);
    p_omega_func = p_omega_handles{i};
    omega_samples = linspace(omega_min, omega_max, num_samples_cdf);
    p_samples = arrayfun(p_omega_func, omega_samples);
    % 归一化和计算CDF（更稳健的版本）
    pdf_area = trapz(omega_samples, p_samples);
    if pdf_area == 0  % 处理面积为零的情况，防止除以零
        p_samples = ones(size(p_samples)) / (omega_max - omega_min); % 均匀分布
    else
        p_samples = p_samples / pdf_area;
    end
   
    cdf_samples = cumtrapz(omega_samples, p_samples);
    cdf_samples = cdf_samples / cdf_samples(end); % 确保 CDF 的最后一个值为 1
    inverse_cdf_funcs{i} = @(u) interp1(cdf_samples, omega_samples, u, 'linear', 'extrap');
end
% 生成样本
X_t_samples = zeros(num_samples, length(t));
for j = 1:num_samples
    phi_i = 2 * pi * rand(1, num_x);
    X_t_current = zeros(size(t));
    for i = 1:num_x
        u_i = rand();
        omega_i = inverse_cdf_funcs{i}(u_i);
        X_t_current = X_t_current + A_i(i) * cos(omega_i * t + phi_i(i));
    end
    X_t_samples(j, :) = X_t_current;
end
% 应用非平稳调制
X_t_samples = a_non_t .* X_t_samples;
end